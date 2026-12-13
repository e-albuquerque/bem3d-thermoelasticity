"""
Pré-processador didático para o solver THERMOSTATIC3D
(MEC 3D Termoelastoestático Linear — elementos quadráticos quad9 e tri6).

Funções principais:
  1. Lê a malha superficial quadrática 3D gerada pelo Gmsh (<file_name>.msh) via meshio.
  2. Converte a numeração local de nós do Gmsh (quad9) para a convenção anti-horária
     do MEC ([0, 4, 1, 5, 2, 6, 3, 7, 8]) e preserva tri6 ([0, 1, 2, 3, 4, 5]).
  3. Verifica automaticamente a topologia fechada e orienta todos os elementos para
     que a normal unitária externa aponte rigorosamente para FORA do sólido
     (suportando domínios simplesmente ou multiplamente conexos via BFS + volume
     orientado / ângulo sólido de Gauss).
  4. Grava o arquivo de entrada 'thermostatic3d.dat' com propriedades materiais 3D,
     conectividades, condições de contorno por elemento (X, Y, Z, T) e pontos internos.
  5. Salva a visualização 3D das faces físicas, normais externas e pontos internos
     em 'malha_3d_cc.png' (backend Agg, sem janelas bloqueantes).
"""

from collections import deque
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import meshio
import input_data


# Permutações nodais Gmsh -> MEC e inversão de orientação (troca sinal da normal)
GMSH_TO_BEM_QUAD9 = np.array([0, 4, 1, 5, 2, 6, 3, 7, 8], dtype=int)
FLIP_BEM_QUAD9 = np.array([0, 7, 6, 5, 4, 3, 2, 1, 8], dtype=int)
FLIP_BEM_TRI6 = np.array([0, 2, 1, 5, 4, 3], dtype=int)

# Quadratura leve (3x3 para quad9, 3 pontos para tri6) para verificação de volume/ângulo sólido
_GL3_X = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
_GL3_W = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
_TRI3_XI1 = np.array([1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0])
_TRI3_XI2 = np.array([1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0])
_TRI3_W = np.array([1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0])


def _extract_real_bc(val):
    """Converte o valor prescrito em input_data.py para float real escalar."""
    if isinstance(val, (list, tuple, np.ndarray)):
        return float(np.real(val[0]))
    if isinstance(val, complex):
        return float(val.real)
    return float(val)


def _eval_shape_and_derivs(ncone, xi1, xi2):
    """Avalia funções de forma e derivadas intrínsecas (mesma convenção do Fortran)."""
    if ncone == 9:
        N = np.array([
            0.25 * xi1 * xi2 * (xi1 - 1.0) * (xi2 - 1.0),
            0.50 * (1.0 - xi1**2) * xi2 * (xi2 - 1.0),
            0.25 * xi1 * xi2 * (xi1 + 1.0) * (xi2 - 1.0),
            0.50 * xi1 * (xi1 + 1.0) * (1.0 - xi2**2),
            0.25 * xi1 * xi2 * (xi1 + 1.0) * (xi2 + 1.0),
            0.50 * (1.0 - xi1**2) * xi2 * (xi2 + 1.0),
            0.25 * xi1 * xi2 * (xi1 - 1.0) * (xi2 + 1.0),
            0.50 * xi1 * (xi1 - 1.0) * (1.0 - xi2**2),
            (1.0 - xi1**2) * (1.0 - xi2**2),
        ])
        dN1 = np.array([
            0.25 * xi2 * (xi2 - 1.0) * (2.0 * xi1 - 1.0),
            -xi1 * xi2 * (xi2 - 1.0),
            0.25 * xi2 * (xi2 - 1.0) * (2.0 * xi1 + 1.0),
            0.50 * (1.0 - xi2**2) * (2.0 * xi1 + 1.0),
            0.25 * xi2 * (xi2 + 1.0) * (2.0 * xi1 + 1.0),
            -xi1 * xi2 * (xi2 + 1.0),
            0.25 * xi2 * (xi2 + 1.0) * (2.0 * xi1 - 1.0),
            0.50 * (1.0 - xi2**2) * (2.0 * xi1 - 1.0),
            -2.0 * xi1 * (1.0 - xi2**2),
        ])
        dN2 = np.array([
            0.25 * xi1 * (xi1 - 1.0) * (2.0 * xi2 - 1.0),
            0.50 * (1.0 - xi1**2) * (2.0 * xi2 - 1.0),
            0.25 * xi1 * (xi1 + 1.0) * (2.0 * xi2 - 1.0),
            -xi1 * xi2 * (xi1 + 1.0),
            0.25 * xi1 * (xi1 + 1.0) * (2.0 * xi2 + 1.0),
            0.50 * (1.0 - xi1**2) * (2.0 * xi2 + 1.0),
            0.25 * xi1 * (xi1 - 1.0) * (2.0 * xi2 + 1.0),
            -xi1 * xi2 * (xi1 - 1.0),
            -2.0 * xi2 * (1.0 - xi1**2),
        ])
    else:
        xi3 = 1.0 - xi1 - xi2
        N = np.array([
            xi1 * (2.0 * xi1 - 1.0),
            xi2 * (2.0 * xi2 - 1.0),
            xi3 * (2.0 * xi3 - 1.0),
            4.0 * xi1 * xi2,
            4.0 * xi2 * xi3,
            4.0 * xi3 * xi1,
        ])
        dN1 = np.array([
            4.0 * xi1 - 1.0,
            0.0,
            1.0 - 4.0 * xi3,
            4.0 * xi2,
            -4.0 * xi2,
            4.0 * (xi3 - xi1),
        ])
        dN2 = np.array([
            0.0,
            4.0 * xi2 - 1.0,
            1.0 - 4.0 * xi3,
            4.0 * xi1,
            4.0 * (xi3 - xi2),
            -4.0 * xi1,
        ])
    return N, dN1, dN2


def element_center_and_normal(elem_nodes, coordinates):
    """Retorna o ponto central físico e o vetor normal unitário externo do elemento MEC."""
    ncone = len(elem_nodes)
    pts = coordinates[elem_nodes]
    xi1, xi2 = (0.0, 0.0) if ncone == 9 else (1.0 / 3.0, 1.0 / 3.0)
    N, dN1, dN2 = _eval_shape_and_derivs(ncone, xi1, xi2)
    x_c = N @ pts
    t1 = dN1 @ pts
    t2 = dN2 @ pts
    cross = np.cross(t1, t2)
    jac = np.linalg.norm(cross)
    return x_c, cross / jac


def _elem_gauss_samples(elem_nodes, coordinates):
    """Gera amostras (x_gp, cross_vec * w) para integrais superficiais de volume/ângulo sólido."""
    ncone = len(elem_nodes)
    pts = coordinates[elem_nodes]
    samples_x = []
    samples_dA = []
    if ncone == 9:
        for i, xi1 in enumerate(_GL3_X):
            for j, xi2 in enumerate(_GL3_X):
                N, dN1, dN2 = _eval_shape_and_derivs(9, xi1, xi2)
                samples_x.append(N @ pts)
                samples_dA.append(np.cross(dN1 @ pts, dN2 @ pts) * (_GL3_W[i] * _GL3_W[j]))
    else:
        for k in range(3):
            N, dN1, dN2 = _eval_shape_and_derivs(6, _TRI3_XI1[k], _TRI3_XI2[k])
            samples_x.append(N @ pts)
            samples_dA.append(np.cross(dN1 @ pts, dN2 @ pts) * _TRI3_W[k])
    return np.asarray(samples_x), np.asarray(samples_dA)


def _directed_corner_edges(elem_nodes):
    """Retorna as arestas orientadas entre vértices de canto do elemento MEC."""
    if len(elem_nodes) == 9:
        corners = [elem_nodes[0], elem_nodes[2], elem_nodes[4], elem_nodes[6]]
    else:
        corners = [elem_nodes[0], elem_nodes[1], elem_nodes[2]]
    m = len(corners)
    return [(int(corners[i]), int(corners[(i + 1) % m])) for i in range(m)]


def _flip_element(elem_nodes):
    """Inverte a orientação nodal de um elemento MEC (invertendo sua normal externa)."""
    arr = np.asarray(elem_nodes, dtype=int)
    if len(arr) == 9:
        return arr[FLIP_BEM_QUAD9]
    return arr[FLIP_BEM_TRI6]


def orient_surface_elements(elements_bem, coordinates):
    """
    Garante que todas as superfícies fechadas da malha 3D tenham orientação
    consistente com normais apontando rigorosamente para FORA do sólido:
      1. Propaga orientação consistente por BFS em cada componente conexa de
         superfície (arestas compartilhadas percorridas em sentidos opostos).
      2. Calcula o volume orientado V_c = (1/3) int (x . n) dGamma de cada casca.
      3. Detecta automaticamente cascas externas (V_c > 0) e eventuais cavidades
         internas (contidas em número ímpar de cascas via ângulo sólido de Gauss,
         exigindo V_c < 0) e inverte as componentes com sinal oposto.
    """
    n_elem = len(elements_bem)
    oriented = [np.array(el, dtype=int, copy=True) for el in elements_bem]

    # Mapa aresta não-orientada -> lista de (elem_idx, u, v)
    edge_map = {}
    for ie, el in enumerate(oriented):
        for u, v in _directed_corner_edges(el):
            key = (u, v) if u < v else (v, u)
            edge_map.setdefault(key, []).append((ie, u, v))

    # Verifica se a malha é uma superfície fechada 2-manifold
    open_edges = [k for k, lst in edge_map.items() if len(lst) != 2]
    if open_edges:
        raise ValueError(
            f"Malha superficial não fechada ou não-variedade: {len(open_edges)} arestas "
            f"não possuem exatamente 2 elementos adjacentes."
        )

    # Adjacência elemento -> vizinhos com flag de inversão relativa
    visited = np.zeros(n_elem, dtype=bool)
    components = []
    n_flipped_bfs = 0

    for start in range(n_elem):
        if visited[start]:
            continue
        comp = []
        queue = deque([start])
        visited[start] = True
        while queue:
            curr = queue.popleft()
            comp.append(curr)
            curr_edges = _directed_corner_edges(oriented[curr])
            for u, v in curr_edges:
                key = (u, v) if u < v else (v, u)
                for nb, nu, nv in edge_map[key]:
                    if nb == curr or visited[nb]:
                        continue
                    # Em uma superfície orientável consistente, a aresta compartilhada
                    # deve aparecer em sentidos OPOSTOS nos dois elementos adjacentes.
                    same_dir = (nu == u and nv == v)
                    if same_dir:
                        oriented[nb] = _flip_element(oriented[nb])
                        n_flipped_bfs += 1
                    visited[nb] = True
                    queue.append(nb)
        components.append(comp)

    # Pré-calcula amostras de Gauss e volume orientado de cada componente conexa
    comp_samples = []
    comp_volumes = []
    comp_areas = []
    for comp in components:
        xs_list = []
        dA_list = []
        for ie in comp:
            sx, sdA = _elem_gauss_samples(oriented[ie], coordinates)
            xs_list.append(sx)
            dA_list.append(sdA)
        xs = np.vstack(xs_list)
        dA = np.vstack(dA_list)
        vol = float(np.sum(np.einsum('ij,ij->i', xs, dA)) / 3.0)
        area = float(np.sum(np.linalg.norm(dA, axis=1)))
        comp_samples.append((xs, dA))
        comp_volumes.append(vol)
        comp_areas.append(area)

    # Determina a paridade de aninhamento (casca externa vs cavidade interna) via ângulo sólido
    n_flipped_shell = 0
    for ic, comp in enumerate(components):
        xs_i, dA_i = comp_samples[ic]
        # Ponto de teste ligeiramente deslocado para dentro/fora da casca i
        p_test = xs_i[0]
        nesting = 0
        for jc in range(len(components)):
            if jc == ic:
                continue
            xs_j, dA_j = comp_samples[jc]
            r_vec = xs_j - p_test[None, :]
            r_norm = np.linalg.norm(r_vec, axis=1)
            # Sinal normalizado de dA_j para apontar para fora da casca j
            sign_j = 1.0 if comp_volumes[jc] >= 0.0 else -1.0
            omega = sign_j * float(np.sum(np.einsum('ij,ij->i', r_vec, dA_j) / (r_norm**3))) / (4.0 * np.pi)
            if abs(omega) > 0.5:
                nesting += 1

        # Casca externa (nesting par): V > 0; cavidade interna (nesting ímpar): V < 0
        desired_sign = 1.0 if (nesting % 2 == 0) else -1.0
        if comp_volumes[ic] * desired_sign < 0.0:
            for ie in comp:
                oriented[ie] = _flip_element(oriented[ie])
                n_flipped_shell += 1
            comp_volumes[ic] = -comp_volumes[ic]

    total_volume = float(sum(comp_volumes))
    total_area = float(sum(comp_areas))
    return oriented, {
        'n_components': len(components),
        'n_flipped_bfs': n_flipped_bfs,
        'n_flipped_shell': n_flipped_shell,
        'total_volume': total_volume,
        'total_area': total_area,
    }


def compute_inodes(file_name, bound_cond):
    """
    Lê <file_name>.msh, extrai todos os elementos quadráticos ('quad9' e 'triangle6'),
    converte a conectividade para o MEC, orienta automaticamente as normais externas
    e associa as condições de contorno das Physical Surfaces.
    """
    msh_file = file_name if file_name.endswith('.msh') else file_name + '.msh'
    mesh = meshio.read(msh_file)
    coordinates = np.asarray(mesh.points, dtype=float)
    field_data = mesh.field_data

    elements_bem = []
    segments_list = []
    cell_types = []

    for ctype in ('quad9', 'triangle6'):
        if ctype in mesh.cells_dict and ctype in mesh.cell_data_dict.get('gmsh:physical', {}):
            cells = mesh.cells_dict[ctype]
            segs = mesh.cell_data_dict['gmsh:physical'][ctype]
            for cell, seg in zip(cells, segs):
                if ctype == 'quad9':
                    elements_bem.append(cell[GMSH_TO_BEM_QUAD9])
                else:
                    elements_bem.append(np.asarray(cell, dtype=int))
                segments_list.append(int(seg))
                cell_types.append(ctype)

    if not elements_bem:
        raise ValueError(
            f"Nenhum elemento quadrático ('quad9' ou 'triangle6') encontrado em '{msh_file}'."
        )

    bc_info = {}
    for key, value in bound_cond.items():
        if key not in field_data:
            raise KeyError(
                f"Physical Surface '{key}' não encontrada em '{msh_file}'. "
                f"Grupos disponíveis: {list(field_data.keys())}"
            )
        bc_info[key] = {
            'segment': int(field_data[key][0]),
            'type_x': int(value['type_x']),
            'value_x': _extract_real_bc(value['value_x']),
            'type_y': int(value['type_y']),
            'value_y': _extract_real_bc(value['value_y']),
            'type_z': int(value['type_z']),
            'value_z': _extract_real_bc(value['value_z']),
            'type_t': int(value['type_t']),
            'value_t': _extract_real_bc(value['value_t']),
        }

    # Orienta automaticamente todos os elementos com normais externas consistentes
    oriented_elements, orient_stats = orient_surface_elements(elements_bem, coordinates)

    unique_nodes = np.unique(np.concatenate([el for el in oriented_elements]))

    return {
        'nodes': unique_nodes,
        'coordinates': coordinates,
        'elements_bem': oriented_elements,
        'segments': np.asarray(segments_list, dtype=int),
        'cell_types': cell_types,
        'bc_info': bc_info,
        'field_data': field_data,
        'orient_stats': orient_stats,
    }


def mount_bcs(segments, bc_info):
    """
    Associa a cada elemento os 4 códigos de condição de contorno (X, Y, Z, T)
    e os respectivos valores escalares reais.
    """
    num_elements = len(segments)
    type_bcs = np.zeros((num_elements, 4), dtype=np.int64)
    val_bcs = np.zeros((num_elements, 4), dtype=np.float64)

    seg_to_bc = {d['segment']: d for d in bc_info.values()}
    for i, seg in enumerate(segments):
        if int(seg) not in seg_to_bc:
            raise KeyError(f"Elemento {i + 1} possui tag física {seg} sem condição de contorno.")
        d = seg_to_bc[int(seg)]
        type_bcs[i, :] = [d['type_x'], d['type_y'], d['type_z'], d['type_t']]
        val_bcs[i, :] = [d['value_x'], d['value_y'], d['value_z'], d['value_t']]

    return type_bcs, val_bcs


def create_input_file(filename, computed_data, int_points, type_bcs, val_bcs, inp_params):
    """
    Grava o arquivo de entrada padrão 'thermostatic3d.dat' para o solver Fortran
    THERMOSTATIC3D (variáveis reais, 4 GDL por nó, elementos quad9 e/ou tri6).
    """
    coordinates = computed_data['coordinates']
    boundary_nodes = computed_data['nodes']
    elements_bem = computed_data['elements_bem']

    num_nodes = len(boundary_nodes)
    num_elements = len(elements_bem)
    num_internal = len(int_points) if int_points is not None else 0

    # Mapeamento 0-based do Gmsh -> 1-based contíguo do MEC
    old_to_new = {int(old_idx): new_id for new_id, old_idx in enumerate(boundary_nodes, start=1)}

    G = float(inp_params['G'])
    nu = float(inp_params['nu'])
    k_t = float(inp_params['k_t'])
    alpha_t = float(inp_params['alpha_t'])
    title = str(inp_params.get('title', 'THERMOSTATIC3D MODEL'))

    with open(filename, 'w', encoding='utf-8') as f:
        # 1. Linha de título
        f.write(f"{title}\n")

        # 2. Dimensões da discretização e propriedades físicas termoelásticas 3D
        f.write(f" {num_nodes} {num_elements} {num_internal}\n")
        f.write(f" {G:.10e} {nu:.10f} {k_t:.10e} {alpha_t:.10e}\n")

        # 3. Coordenadas dos nós de contorno (1-based)
        for old_idx in boundary_nodes:
            nid = old_to_new[int(old_idx)]
            x, y, z = coordinates[old_idx]
            f.write(f" {nid:6d} {x:18.10e} {y:18.10e} {z:18.10e}\n")

        # 4. Conectividades dos elementos quadráticos (quad9 ou tri6)
        for ie, el in enumerate(elements_bem, start=1):
            ncone = len(el)
            nodes_str = " ".join(str(old_to_new[int(idx)]) for idx in el)
            f.write(f" {ie:5d} {ncone:2d} {nodes_str}\n")

        # 5. Condições de contorno (4 linhas por elemento: X, Y, Z, T)
        for ie, el in enumerate(elements_bem, start=1):
            ncone = len(el)
            for dof in range(4):
                val_str = " ".join(f"{val_bcs[ie - 1, dof]:.10e}" for _ in range(ncone))
                f.write(f" {ie:5d} {type_bcs[ie - 1, dof]:1d} {val_str}\n")

        # 6. Coordenadas dos pontos internos
        if num_internal > 0:
            for pt in int_points:
                f.write(f" {float(pt[0]):18.10e} {float(pt[1]):18.10e} {float(pt[2]):18.10e}\n")


def plot_mesh_physical_entities(computed_data, int_points=None,
                                save_filename='malha_3d_cc.png', show_normals=True):
    """
    Renderiza em 3D (duas vistas complementares) todas as faces físicas da malha
    quadrática preservando a curvatura dos nós de borda (8 nós em quad9 e 6 em tri6),
    os vetores normais externos e os pontos internos no domínio.
    """
    from matplotlib.ticker import MaxNLocator

    coords = computed_data['coordinates']
    elements_bem = computed_data['elements_bem']
    segments = computed_data['segments']
    field_data = computed_data['field_data']
    tag_to_name = {int(val[0]): name for name, val in field_data.items()}

    fig = plt.figure(figsize=(15.2, 6.8))
    views = [
        (121, 24, 38, '(a) Vista Externa (Casca + Normais)'),
        (122, 22, 132, '(b) Vista em Corte (Planos de Simetria + Cavidade)'),
    ]

    cmap = plt.get_cmap('tab10')
    unique_tags = sorted(set(int(s) for s in segments))
    b_coords = coords[computed_data['nodes']]
    span = float(np.max(b_coords.max(axis=0) - b_coords.min(axis=0)))
    mins = b_coords.min(axis=0)
    maxs = b_coords.max(axis=0)
    pad = 0.10 * span

    centers = []
    normals = []
    if show_normals:
        for el in elements_bem:
            xc, nvec = element_center_and_normal(el, coords)
            centers.append(xc)
            normals.append(nvec)
        centers = np.asarray(centers)
        normals = np.asarray(normals)

    handles = []
    for v_idx, (subplot_spec, elev, azim, sub_title) in enumerate(views):
        ax = fig.add_subplot(subplot_spec, projection='3d')

        for idx_t, tag in enumerate(unique_tags):
            name = tag_to_name.get(tag, f'Tag {tag}')
            color = cmap(idx_t % 10)
            tag_verts = []
            n_q9 = 0
            n_t6 = 0

            for el, seg in zip(elements_bem, segments):
                if int(seg) != tag:
                    continue
                if len(el) == 9:
                    tag_verts.append(coords[el[:8]])
                    n_q9 += 1
                else:
                    tag_verts.append(coords[el[[0, 3, 1, 4, 2, 5]]])
                    n_t6 += 1

            if tag_verts:
                # Deixa a casca externa mais translúcida para revelar a cavidade e os pontos internos
                face_alpha = 0.34 if name.lower() == 'outer' else 0.72
                poly = Poly3DCollection(
                    tag_verts,
                    facecolors=color,
                    edgecolors='#222222',
                    linewidths=0.50,
                    alpha=face_alpha,
                )
                ax.add_collection3d(poly)
                if v_idx == 0:
                    parts = []
                    if n_q9 > 0:
                        parts.append(f"{n_q9} quad9")
                    if n_t6 > 0:
                        parts.append(f"{n_t6} tri6")
                    handles.append(
                        mpatches.Patch(
                            facecolor=color,
                            edgecolor='#222222',
                            alpha=max(face_alpha, 0.55),
                            label=f"{name} ({', '.join(parts)})",
                        )
                    )

        if show_normals and len(centers) > 0:
            arrow_len = 0.085 * span
            ax.quiver(
                centers[:, 0], centers[:, 1], centers[:, 2],
                normals[:, 0] * arrow_len, normals[:, 1] * arrow_len, normals[:, 2] * arrow_len,
                color='#2b2b2b', linewidth=0.70, arrow_length_ratio=0.30, alpha=0.80,
            )
            if v_idx == 0:
                handles.append(
                    Line2D([0], [0], color='#2b2b2b', lw=1.2, label='Normais externas $\\mathbf{n}$')
                )

        if int_points is not None and len(int_points) > 0:
            ipts = np.asarray(int_points, dtype=float)
            ax.scatter(
                ipts[:, 0], ipts[:, 1], ipts[:, 2],
                color='#b30000', edgecolors='white', linewidths=0.45,
                s=44, depthshade=False, zorder=10,
            )
            if v_idx == 0:
                handles.append(
                    Line2D(
                        [0], [0], marker='o', color='w',
                        markerfacecolor='#b30000', markeredgecolor='white', markersize=7.5,
                        label=f"Pontos internos ({len(ipts)} pts)",
                    )
                )

        ax.set_xlim(mins[0] - pad, maxs[0] + pad)
        ax.set_ylim(mins[1] - pad, maxs[1] + pad)
        ax.set_zlim(mins[2] - pad, maxs[2] + pad)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.zaxis.set_major_locator(MaxNLocator(5))
        ax.set_box_aspect([1, 1, 1])
        ax.view_init(elev=elev, azim=azim)
        ax.set_xlabel('$X$ (m)', fontsize=10.5, labelpad=6)
        ax.set_ylabel('$Y$ (m)', fontsize=10.5, labelpad=6)
        ax.set_zlabel('$Z$ (m)', fontsize=10.5, labelpad=6)
        ax.set_title(sub_title, fontsize=11.2, pad=10)

    n_q9_tot = sum(1 for t in computed_data['cell_types'] if t == 'quad9')
    n_t6_tot = sum(1 for t in computed_data['cell_types'] if t == 'triangle6')
    fig.suptitle(
        f"Malha 3D Quadrática ({len(computed_data['nodes'])} nós, "
        f"{n_q9_tot} quad9 + {n_t6_tot} tri6) — Entidades Físicas, Normais e Pontos Internos",
        fontsize=12.8, y=0.98,
    )

    if handles:
        fig.legend(
            handles=handles,
            loc='lower center',
            bbox_to_anchor=(0.5, -0.02),
            ncol=min(len(handles), 4),
            title='Entidades Físicas (Gmsh) e Pontos Internos',
            fontsize=9.2,
            title_fontsize=10.0,
            frameon=True,
        )

    plt.tight_layout(rect=[0.0, 0.08, 1.0, 0.94])
    if save_filename:
        plt.savefig(save_filename, dpi=300, bbox_inches='tight')
        print(f"Visualização 3D da malha salva em '{save_filename}'.")
    plt.close(fig)


def generate_preprocessing(output_filename=None, plot_filename='malha_3d_cc.png'):
    """Executa todo o pipeline de pré-processamento a partir de input_data.py e <file_name>.msh."""
    inp_params = input_data.input_data()
    if output_filename is None:
        output_filename = inp_params.get('dat_file', 'thermostatic3d.dat')

    computed_data = compute_inodes(inp_params['file_name'], inp_params['bound_cond'])
    type_bcs, val_bcs = mount_bcs(computed_data['segments'], computed_data['bc_info'])
    int_points = np.asarray(inp_params.get('int_points', []), dtype=float)
    if int_points.size == 0:
        int_points = np.empty((0, 3), dtype=float)

    create_input_file(output_filename, computed_data, int_points, type_bcs, val_bcs, inp_params)

    st = computed_data['orient_stats']
    n_q9 = sum(1 for t in computed_data['cell_types'] if t == 'quad9')
    n_t6 = sum(1 for t in computed_data['cell_types'] if t == 'triangle6')
    print("=" * 72)
    print(f" Pré-processamento THERMOSTATIC3D concluído -> '{output_filename}'")
    print(f"   Nós de contorno      : {len(computed_data['nodes'])}")
    print(f"   Elementos quadráticos: {len(type_bcs)} ({n_q9} quad9 + {n_t6} tri6)")
    print(f"   Pontos internos      : {len(int_points)}")
    print(f"   Cascas fechadas      : {st['n_components']} "
          f"(reorientados: {st['n_flipped_bfs']} BFS, {st['n_flipped_shell']} casca)")
    print(f"   Área superficial     : {st['total_area']:.6f} m^2")
    print(f"   Volume orientado     : {st['total_volume']:.6f} m^3")
    print("=" * 72)

    if plot_filename:
        plot_mesh_physical_entities(computed_data, int_points=int_points, save_filename=plot_filename)

    return computed_data, int_points


if __name__ == '__main__':
    generate_preprocessing()
