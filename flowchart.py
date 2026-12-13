"""
Fluxograma didático da arquitetura modular do programa THERMOSTATIC3D
(Fortran 2008 + OpenMP + LAPACK DGESV — MEC 3D Termoelastoestático Linear).
"""
import os
import graphviz

msys_bin = r"C:\msys64\ucrt64\bin"
if os.path.isdir(msys_bin) and msys_bin.lower() not in os.environ.get("PATH", "").lower():
    os.environ["PATH"] = os.environ.get("PATH", "") + os.pathsep + msys_bin

dot = graphviz.Digraph(comment='Flowchart 3D Linear Thermoelastostatics BEM', format='png')
dot.attr(rankdir='TB', compound='true', dpi='300', nodesep='0.45', ranksep='0.50')

node_attr = {
    'shape': 'box',
    'style': 'filled,rounded',
    'fillcolor': '#d4edda',
    'color': '#2e7d32',
    'fontname': 'sans-serif',
    'fontsize': '10',
    'margin': '0.16,0.10',
}
oval_attr = {
    'shape': 'ellipse',
    'style': 'filled',
    'fillcolor': '#e8eaf6',
    'color': '#3f51b5',
    'fontname': 'sans-serif',
    'fontsize': '10',
}
file_attr = {
    'shape': 'parallelogram',
    'style': 'filled',
    'fillcolor': '#fff8e1',
    'color': '#f9a825',
    'fontname': 'sans-serif',
    'fontsize': '9.5',
    'margin': '0.12,0.08',
}

dot.node('BEGIN', 'BEGIN', **oval_attr)
dot.node('END', 'END', **oval_attr)

with dot.subgraph(name='cluster_main') as c:
    c.attr(
        label='PROGRAM THERMOSTATIC3D (Fortran 2008 + OpenMP + LAPACK DGESV)',
        fontname='sans-serif',
        fontsize='11.5',
        style='dashed,rounded',
        color='#555555',
        bgcolor='#fafafa',
        margin='16',
    )

    with c.subgraph() as row1:
        row1.attr(rank='same')
        row1.node('INFILE', 'thermostatic3d.dat\n(Gmsh quad9 / tri6)', **file_attr)
        row1.node('IO_IN', '1. bem_io_and_postproc\nread_input_file +\ninit_material_constants', **node_attr)
        row1.node('GEO', '2. bem_geometry (OpenMP)\nprecompute_elements_gauss\n(6x6 quad9 / 4x4 tri6)', **node_attr)
        row1.node('ASM', '3. bem_assembly + bem_kernels\nassemble_hg_matrices (OpenMP)\nKelvin + Laplace + Rizzo-Shippy 3D', **node_attr)

    with c.subgraph() as row2:
        row2.attr(rank='same')
        row2.node('OUTFILE', 'saidaTermoEstatica3D.dat\nbound_results.dat\nstresses.dat | internal_points.dat', **file_attr)
        row2.node('IO_OUT', '7. bem_io_and_postproc\nwrite_results + stresses\n+ internal_points + balanco', **node_attr)
        row2.node('STR', '6. bem_stress (OpenMP)\nTraction-Recovery 3D (Duhamel-Neumann)\n+ Pontos Internos (Somigliana + Rizzo-Shippy)', **node_attr)
        row2.node('SOL', '5. bem_solver\nsolve_thermoelastic_system_3d\n(Equilibracao + 6 RBM + DGESV)', **node_attr)
        row2.node('BC', '4. bem_assembly\napply_boundary_conditions\n(Escalonamento por G e k_t)', **node_attr)

    # Fluxo em S: esquerda->direita na linha 1, desce para linha 2, direita->esquerda na linha 2
    c.edge('INFILE', 'IO_IN')
    c.edge('IO_IN', 'GEO')
    c.edge('GEO', 'ASM')
    c.edge('ASM', 'BC')
    c.edge('BC', 'SOL')
    c.edge('SOL', 'STR')
    c.edge('STR', 'IO_OUT')
    c.edge('IO_OUT', 'OUTFILE')

dot.edge('BEGIN', 'INFILE')
dot.edge('OUTFILE', 'END')

with dot.subgraph(name='cluster_legend') as leg:
    leg.attr(label='Legenda', fontname='sans-serif', fontsize='10',
             color='#333333', style='solid', bgcolor='#ffffff')
    leg.attr(rank='same')
    leg.node('leg_se', 'Inicio / Fim', **oval_attr)
    leg.node('leg_sub', 'Modulo / Subrotina', **node_attr)
    leg.node('leg_file', 'Arquivo de Dados', **file_attr)
    leg.edge('leg_se', 'leg_sub', style='invis')
    leg.edge('leg_sub', 'leg_file', style='invis')

dot.render('diagrama_graphviz', format='png', cleanup=True)
print("O fluxograma 3D foi exportado com sucesso como 'diagrama_graphviz.png'!")
