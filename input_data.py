"""
Parâmetros físicos, geometria de referência e condições de contorno do problema
padrão de validação de Termoelastoestática Linear 3D pelo Método dos Elementos
de Contorno (THERMOSTATIC3D — elementos isoparamétricos quadráticos quad9/tri6,
formulação de contorno de Rizzo & Shippy sem integrais de domínio).

Problema benchmark clássico com solução analítica exata fechada 3D
(Fourier + Lamé-Timoshenko & Goodier, 1970, Cap. 14, Seção 152):
  Oitante simétrico de uma esfera espessa vazada (a <= r <= b, x, y, z >= 0):
    - Face esférica interna 'inner' (r = a): livre de trações (t = 0), temperatura Theta_a
    - Face esférica externa 'outer' (r = b): livre de trações (t = 0), temperatura Theta_b
    - Planos de simetria 'sym_x' (x = 0), 'sym_y' (y = 0), 'sym_z' (z = 0):
      apoio liso normal (u_n = 0, trações tangenciais nulas) e face adiabática (q_n = 0).

Para analisar outra geometria 3D (ex.: cubo confinado, placa espessa com furo,
cavidade cilíndrica/esférica), basta editar o arquivo .geo e este arquivo
input_data.py (desativando compare_analytical = False se não for a esfera).
"""
import numpy as np


def input_data():
    """
    Retorna o dicionário completo de configuração do modelo termoelastoestático 3D.

    Convenção das condições de contorno por Physical Surface (bound_cond):
      - type_x, type_y, type_z : 0 = deslocamento u_i prescrito
                                 1 = tração termoelástica total t_i prescrita
      - type_t                 : 0 = variação de temperatura theta = T - T0 prescrita
                                 1 = fluxo de calor normal externo q_n = -k_t * dtheta/dn
    """
    title = 'THICK HOLLOW SPHERE OCTANT UNDER RADIAL THERMAL GRADIENT (3D BEM QUAD9/TRI6)'
    file_name = 'esfera'
    dat_file = 'thermostatic3d.dat'

    # Geometria e temperaturas estacionárias da esfera espessa vazada (a <= r <= b)
    a = 1.0          # Raio interno da cavidade esférica [m]
    b = 2.0          # Raio externo da esfera espessa [m]
    Theta_a = 100.0  # Variação de temperatura na superfície interna r = a [K]
    Theta_b = 0.0    # Variação de temperatura na superfície externa r = b [K]

    # Propriedades físicas isotrópicas 3D do material (sistema coerente: MPa, m, W/(m*K), K)
    G = 80000.0               # Módulo de cisalhamento G (mu) [MPa]
    nu = 0.25                 # Coeficiente de Poisson (nu) [-]
    E = 2.0 * G * (1.0 + nu)  # Módulo de Young E = 200000 MPa (200 GPa)
    k_t = 50.0                # Condutividade térmica k_t [W/(m*K)]
    alpha_t = 1.2e-5          # Coeficiente de dilatação térmica linear alpha_t [1/K]

    # Constantes constitutivas termoelásticas 3D derivadas (idênticas ao Fortran)
    lam = 2.0 * G * nu / (1.0 - 2.0 * nu)
    gamma_t = (3.0 * lam + 2.0 * G) * alpha_t
    beta_t = (1.0 + nu) * alpha_t / (1.0 - nu)

    # Condições de contorno termoelásticas estacionárias por Physical Surface
    bound_cond = {
        'inner': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_z': 1, 'value_z': 0.0,
            'type_t': 0, 'value_t': Theta_a,
        },
        'outer': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_z': 1, 'value_z': 0.0,
            'type_t': 0, 'value_t': Theta_b,
        },
        'sym_x': {
            'type_x': 0, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_z': 1, 'value_z': 0.0,
            'type_t': 1, 'value_t': 0.0,
        },
        'sym_y': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 0, 'value_y': 0.0,
            'type_z': 1, 'value_z': 0.0,
            'type_t': 1, 'value_t': 0.0,
        },
        'sym_z': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_z': 0, 'value_z': 0.0,
            'type_t': 1, 'value_t': 0.0,
        },
    }

    # Linha radial de pontos internos no interior do oitante ao longo de uma
    # direção oblíqua assimétrica (polar = 52°, azimute = 37°), afastada dos
    # planos de simetria e exercitando simultaneamente todas as 6 componentes
    # cartesianas do tensor de tensões (incluindo s_xy, s_yz, s_zx /= 0).
    polar_deg = 52.0
    azim_deg = 37.0
    th_ray = np.deg2rad(polar_deg)
    ph_ray = np.deg2rad(azim_deg)
    dir_vec = np.array([
        np.sin(th_ray) * np.cos(ph_ray),
        np.sin(th_ray) * np.sin(ph_ray),
        np.cos(th_ray),
    ])
    r_pts = np.linspace(a + 0.08 * (b - a), b - 0.08 * (b - a), 19)
    int_points = (r_pts[:, None] * dir_vec[None, :]).tolist()

    # Ativa/desativa a validação contra a solução analítica exata da esfera vazada
    compare_analytical = True

    return {
        'title': title,
        'file_name': file_name,
        'dat_file': dat_file,
        'G': G,
        'nu': nu,
        'E': E,
        'k_t': k_t,
        'alpha_t': alpha_t,
        'lam': lam,
        'gamma_t': gamma_t,
        'beta_t': beta_t,
        'bound_cond': bound_cond,
        'int_points': int_points,
        'a': a,
        'b': b,
        'Theta_a': Theta_a,
        'Theta_b': Theta_b,
        'polar_deg': polar_deg,
        'azim_deg': azim_deg,
        'compare_analytical': compare_analytical,
    }


if __name__ == '__main__':
    d = input_data()
    print(f"Título              : {d['title']}")
    print(f"Geometria / Entrada : {d['file_name']}.msh -> {d['dat_file']}")
    print(f"Superfícies físicas : {list(d['bound_cond'].keys())}")
    print(f"Material 3D         : G = {d['G']:.1f}, nu = {d['nu']:.3f}, E = {d['E']:.1f}, "
          f"k_t = {d['k_t']:.2f}, alpha_t = {d['alpha_t']:.2e}")
    print(f"Constantes 3D       : lambda = {d['lam']:.2f} | gamma_t = {d['gamma_t']:.4f} | beta_t = {d['beta_t']:.4e}")
    print(f"Pontos internos     : {len(d['int_points'])} pontos")
