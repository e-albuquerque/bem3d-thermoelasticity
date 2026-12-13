"""
Pós-processador didático para o solver THERMOSTATIC3D
(MEC 3D Termoelastoestático Linear — elementos quadráticos quad9 e tri6).

Funções principais:
  1. Lê os arquivos tabulares exportados pelo Fortran:
       - 'bound_results.dat'   : deslocamentos, temperatura, trações e fluxo no contorno
       - 'stresses.dat'        : tensões no contorno (Traction-Recovery 3D), principais e von Mises
       - 'internal_points.dat' : u, theta, q, sigma, principais e von Mises nos pontos internos
  2. Gera o painel geral 'campos_termoelasticos_3d.png', válido para qualquer
     geometria 3D analisada pelo THERMOSTATIC3D.
  3. Quando compare_analytical = True em input_data.py, calcula a solução analítica
     exata 3D fechada da esfera espessa vazada (Fourier + Lamé-Timoshenko & Goodier,
     1970, Cap. 14, Seção 152), imprime tabela completa de erros relativos L2 e
     gera a figura de validação 'validacao_esfera_3d.png'.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import input_data


def analytical_hollow_sphere(r_vals, params, coords=None):
    """
    Solução analítica exata fechada de Termoelastoestática Linear 3D
    (Fourier + Lamé-Timoshenko & Goodier, 1970, Cap. 14, Seção 152) para uma
    esfera espessa vazada (a <= r <= b), livre de trações em r = a e r = b e
    submetida às temperaturas estacionárias Theta_a (em r = a) e Theta_b (em r = b).

    Retorna dicionário com:
      - theta    : variação estacionária de temperatura theta(r)
      - q_r      : fluxo de calor radial q_r(r) = -k_t * d(theta)/dr
      - u_r      : deslocamento radial u_r(r)
      - sigma_rr : tensão termoelástica total radial sigma_rr(r)
      - sigma_tt : tensões tangenciais sigma_tt(r) = sigma_pp(r)
      - sigma_vm : tensão equivalente de von Mises |sigma_tt - sigma_rr|
      - sigma_1, sigma_2, sigma_3 : tensões principais ordenadas decrescentemente
      e, se coords (N, 3) for informado, todas as componentes cartesianas exatas:
      (ux, uy, uz, qx, qy, qz, sxx, syy, szz, sxy, syz, szx).
    """
    a = float(params['a'])
    b = float(params['b'])
    theta_a = float(params['Theta_a'])
    theta_b = float(params['Theta_b'])
    G = float(params['G'])
    nu = float(params['nu'])
    E = 2.0 * G * (1.0 + nu)
    k_t = float(params['k_t'])
    alpha_t = float(params['alpha_t'])
    beta_t = (1.0 + nu) * alpha_t / (1.0 - nu)

    dtheta = theta_a - theta_b
    b_m_a = b - a
    b3_m_a3 = b**3 - a**3
    c1 = (b * theta_b - a * theta_a) / b_m_a
    c2 = a * b * dtheta / b_m_a

    r = np.asarray(r_vals, dtype=float)

    # 1. Condução estacionária esférica de Fourier: nabla^2 theta = 0
    theta = c1 + c2 / r
    q_r = k_t * c2 / (r**2)

    # 2. Integral térmica esférica I(r) = int_a^r theta(rho) * rho^2 d(rho)
    int_r = c1 * (r**3 - a**3) / 3.0 + c2 * (r**2 - a**2) / 2.0
    int_b = c1 * b3_m_a3 / 3.0 + c2 * (b**2 - a**2) / 2.0

    # 3. Deslocamento radial exato u_r(r)
    u_r = (
        beta_t * int_r / (r**2)
        + (alpha_t / (1.0 - nu))
        * (2.0 * (1.0 - 2.0 * nu) * r + (1.0 + nu) * (a**3) / (r**2))
        * (int_b / b3_m_a3)
    )

    # 4. Tensões termoelásticas autoequilibradas exatas de Lamé-Timoshenko 3D
    pref = (E * alpha_t * dtheta / (1.0 - nu)) * (a * b / b3_m_a3)
    s_ab = a**2 + a * b + b**2
    sigma_rr = pref * ((a + b) - s_ab / r + (a**2 * b**2) / (r**3))
    sigma_tt = pref * ((a + b) - 0.5 * s_ab / r - 0.5 * (a**2 * b**2) / (r**3))
    sigma_vm = np.abs(sigma_tt - sigma_rr)

    s_max = np.maximum(sigma_rr, sigma_tt)
    s_min = np.minimum(sigma_rr, sigma_tt)
    sigma_1 = s_max
    sigma_2 = sigma_tt.copy()
    sigma_3 = s_min

    out = {
        'theta': theta,
        'q_r': q_r,
        'u_r': u_r,
        'sigma_rr': sigma_rr,
        'sigma_tt': sigma_tt,
        'sigma_vm': sigma_vm,
        'sigma_1': sigma_1,
        'sigma_2': sigma_2,
        'sigma_3': sigma_3,
    }

    if coords is not None:
        xyz = np.asarray(coords, dtype=float)
        er = xyz / r[:, None]
        out['ux'] = u_r * er[:, 0]
        out['uy'] = u_r * er[:, 1]
        out['uz'] = u_r * er[:, 2]
        out['qx'] = q_r * er[:, 0]
        out['qy'] = q_r * er[:, 1]
        out['qz'] = q_r * er[:, 2]
        ds = sigma_rr - sigma_tt
        out['sxx'] = sigma_tt + ds * er[:, 0] * er[:, 0]
        out['syy'] = sigma_tt + ds * er[:, 1] * er[:, 1]
        out['szz'] = sigma_tt + ds * er[:, 2] * er[:, 2]
        out['sxy'] = ds * er[:, 0] * er[:, 1]
        out['syz'] = ds * er[:, 1] * er[:, 2]
        out['szx'] = ds * er[:, 2] * er[:, 0]

    return out


def _load_table(path):
    """Lê arquivo tabular ignorando cabeçalhos '#' e garante array 2D."""
    p = Path(path)
    if not p.exists():
        return np.empty((0, 0), dtype=float)
    data = np.loadtxt(p, comments='#')
    if data.size == 0:
        return np.empty((0, 0), dtype=float)
    return np.atleast_2d(data)


def plot_general_results_3d(bnd, strs, intr, out_png='campos_termoelasticos_3d.png'):
    """
    Gera um painel geral 2x2 válido para QUALQUER geometria 3D analisada pelo
    THERMOSTATIC3D (deformada + temperatura + fluxo, von Mises 3D, deslocamentos
    e perfil de tensões cartesianas nos pontos internos).
    """
    node_id = bnd[:, 0]
    xb, yb, zb = bnd[:, 1], bnd[:, 2], bnd[:, 3]
    ux, uy, uz, theta_b = bnd[:, 4], bnd[:, 5], bnd[:, 6], bnd[:, 7]
    u_mag = np.sqrt(ux**2 + uy**2 + uz**2)

    fig = plt.figure(figsize=(14.2, 10.6))

    # (a) Nuvem 3D deformada ampliada colorida pela temperatura + fluxo interno
    ax1 = fig.add_subplot(221, projection='3d')
    span = max(np.ptp(xb), np.ptp(yb), np.ptp(zb), 1e-6)
    max_u = max(float(np.max(u_mag)), 1e-15)
    scale_def = 0.08 * span / max_u
    ax1.scatter(xb, yb, zb, color='lightgray', s=10, alpha=0.45, label='Indeformado')
    sc1 = ax1.scatter(
        xb + scale_def * ux, yb + scale_def * uy, zb + scale_def * uz,
        c=theta_b, cmap='coolwarm', s=24, edgecolors='k', linewidths=0.25,
        label=f'Deformado ({scale_def:.0f}x)',
    )
    if intr.size > 0:
        q_int = intr[:, 8:11]
        q_max = max(float(np.max(np.linalg.norm(q_int, axis=1))), 1e-15)
        q_sc = 0.10 * span / q_max
        ax1.quiver(
            intr[:, 1], intr[:, 2], intr[:, 3],
            q_int[:, 0] * q_sc, q_int[:, 1] * q_sc, q_int[:, 2] * q_sc,
            color='#222222', linewidth=1.0, arrow_length_ratio=0.30, label=r'Fluxo $\mathbf{q}$',
        )
    cb1 = fig.colorbar(sc1, ax=ax1, shrink=0.72, pad=0.08)
    cb1.set_label(r'Temperatura $\theta = T - T_0$ (K)')
    ax1.set_xlabel('$X$ (m)')
    ax1.set_ylabel('$Y$ (m)')
    ax1.set_zlabel('$Z$ (m)')
    ax1.xaxis.set_major_locator(MaxNLocator(5))
    ax1.yaxis.set_major_locator(MaxNLocator(5))
    ax1.zaxis.set_major_locator(MaxNLocator(5))
    ax1.set_box_aspect([1, 1, 1])
    ax1.view_init(elev=24, azim=38)
    ax1.set_title('(a) Deformada 3D, Temperatura e Fluxo Interno', fontsize=11)
    ax1.legend(loc='upper left', fontsize=8.2)

    # (b) Mapa 3D de tensão equivalente de von Mises (Contorno Traction-Recovery + Internos)
    ax2 = fig.add_subplot(222, projection='3d')
    vm_bnd = strs[:, 10]
    vmin = float(np.min(vm_bnd))
    vmax = float(np.max(vm_bnd))
    if intr.size > 0:
        vmin = min(vmin, float(np.min(intr[:, 17])))
        vmax = max(vmax, float(np.max(intr[:, 17])))
    sc2 = ax2.scatter(
        strs[:, 1], strs[:, 2], strs[:, 3],
        c=vm_bnd, cmap='plasma', vmin=vmin, vmax=vmax,
        s=26, edgecolors='k', linewidths=0.2, label='Contorno (Traction-Recovery)',
    )
    if intr.size > 0:
        ax2.scatter(
            intr[:, 1], intr[:, 2], intr[:, 3],
            c=intr[:, 17], cmap='plasma', vmin=vmin, vmax=vmax,
            marker='D', s=38, edgecolors='white', linewidths=0.5, label='Pontos internos',
        )
    cb2 = fig.colorbar(sc2, ax=ax2, shrink=0.72, pad=0.08)
    cb2.set_label(r'Tensão de von Mises $\sigma_{\mathrm{vm}}$ (MPa)')
    ax2.set_xlabel('$X$ (m)')
    ax2.set_ylabel('$Y$ (m)')
    ax2.set_zlabel('$Z$ (m)')
    ax2.xaxis.set_major_locator(MaxNLocator(5))
    ax2.yaxis.set_major_locator(MaxNLocator(5))
    ax2.zaxis.set_major_locator(MaxNLocator(5))
    ax2.set_box_aspect([1, 1, 1])
    ax2.view_init(elev=24, azim=38)
    ax2.set_title(r'(b) Tensão Equivalente de von Mises $\sigma_{\mathrm{vm}}$ (3D)', fontsize=11)
    ax2.legend(loc='upper left', fontsize=8.2)

    # (c) Norma do deslocamento e temperatura ao longo dos nós de contorno
    ax3 = fig.add_subplot(223)
    ax3_r = ax3.twinx()
    l1 = ax3.plot(node_id, u_mag * 1e3, color='#1f5aa6', lw=1.15, label=r'$\|\mathbf{u}\|$ (mm)')
    l2 = ax3_r.plot(node_id, theta_b, color='crimson', lw=1.05, ls='--', label=r'$\theta$ (K)')
    u_mm = u_mag * 1e3
    u_sp = max(float(np.ptp(u_mm)), 1e-6)
    th_sp = max(float(np.ptp(theta_b)), 1.0)
    ax3.set_ylim(float(np.min(u_mm)) - 0.08 * u_sp, float(np.max(u_mm)) + 0.24 * u_sp)
    ax3_r.set_ylim(float(np.min(theta_b)) - 0.08 * th_sp, float(np.max(theta_b)) + 0.24 * th_sp)
    ax3.set_xlabel('Índice do nó de contorno')
    ax3.set_ylabel(r'Magnitude do deslocamento $\|\mathbf{u}\|$ (mm)', color='#1f5aa6')
    ax3_r.set_ylabel(r'Temperatura $\theta$ (K)', color='crimson')
    ax3.set_title('(c) Deslocamento Total e Temperatura nos Nós de Contorno', fontsize=11)
    ax3.grid(True, linestyle='--', alpha=0.45)
    lines = l1 + l2
    ax3.legend(lines, [ln.get_label() for ln in lines], loc='upper right', ncol=2, fontsize=8.6, frameon=True)

    # (d) Tensor de tensões cartesianas e von Mises nos pontos internos
    ax4 = fig.add_subplot(224)
    if intr.size > 0:
        pid = intr[:, 0]
        ax4.plot(pid, intr[:, 11], 'o-', ms=3.8, lw=1.3, label=r'$\sigma_{xx}$')
        ax4.plot(pid, intr[:, 12], 's-', ms=3.8, lw=1.3, label=r'$\sigma_{yy}$')
        ax4.plot(pid, intr[:, 13], '^-', ms=3.8, lw=1.3, label=r'$\sigma_{zz}$')
        ax4.plot(pid, intr[:, 14], 'v--', ms=3.5, lw=1.1, label=r'$\sigma_{xy}$')
        ax4.plot(pid, intr[:, 15], 'd--', ms=3.5, lw=1.1, label=r'$\sigma_{yz}$')
        ax4.plot(pid, intr[:, 16], 'x--', ms=4.0, lw=1.1, label=r'$\sigma_{zx}$')
        ax4.plot(pid, intr[:, 17], 'k-', lw=2.0, label=r'$\sigma_{\mathrm{vm}}$')
        ax4.axhline(0.0, color='gray', lw=0.8, ls=':')
        ax4.set_xlabel('Índice do ponto interno')
        ax4.set_ylabel('Tensão termoelástica total (MPa)')
        ax4.set_title('(d) Tensor de Tensões de Cauchy e von Mises nos Pontos Internos', fontsize=11)
        ax4.legend(loc='best', ncol=2, fontsize=8.4)
    else:
        ax4.plot(node_id, strs[:, 10], 'k-', lw=1.3, label=r'$\sigma_{\mathrm{vm}}$ contorno')
        ax4.set_xlabel('Índice do nó de contorno')
        ax4.set_ylabel('Tensão de von Mises (MPa)')
        ax4.set_title('(d) Tensão de von Mises no Contorno', fontsize=11)
        ax4.legend(loc='best', fontsize=9.0)
    ax4.grid(True, linestyle='--', alpha=0.45)

    fig.suptitle('THERMOSTATIC3D — Campos Termoelastoestáticos 3D no Contorno e no Domínio',
                 fontsize=13.2, y=0.995)
    fig.tight_layout(pad=1.8)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Figura geral 3D salva em '{out_png}'.")


def _project_radial_and_tangential_stress(xyz, sig_cart):
    """
    Projeta o tensor cartesiano [sxx, syy, szz, sxy, syz, szx] na direção radial
    e_r = xyz / r e calcula:
      - sigma_rr = e_r^T * sigma * e_r
      - sigma_tt_avg = 0.5 * (tr(sigma) - sigma_rr)  (média exata das duas tensões tangenciais)
    """
    r = np.linalg.norm(xyz, axis=1)
    er = xyz / r[:, None]
    sxx, syy, szz = sig_cart[:, 0], sig_cart[:, 1], sig_cart[:, 2]
    sxy, syz, szx = sig_cart[:, 3], sig_cart[:, 4], sig_cart[:, 5]

    srr = (
        sxx * er[:, 0]**2 + syy * er[:, 1]**2 + szz * er[:, 2]**2
        + 2.0 * (sxy * er[:, 0] * er[:, 1] + syz * er[:, 1] * er[:, 2] + szx * er[:, 2] * er[:, 0])
    )
    stt = 0.5 * ((sxx + syy + szz) - srr)
    return r, er, srr, stt


def plot_hollow_sphere_validation(bnd, strs, intr, inp_params, out_png='validacao_esfera_3d.png'):
    """
    Compara todos os campos calculados pelo MEC 3D (contorno + Traction-Recovery +
    pontos internos) contra a solução analítica exata fechada da esfera espessa vazada.
    """
    a = float(inp_params['a'])
    b = float(inp_params['b'])
    r_fine = np.linspace(a, b, 400)
    ex_fine = analytical_hollow_sphere(r_fine, inp_params)

    # --- 1. Contorno (deslocamentos, temperatura, fluxo de reação e Traction-Recovery) ---
    xyz_b = bnd[:, 1:4]
    rb, er_b, srr_b, stt_b = _project_radial_and_tangential_stress(xyz_b, strs[:, 4:10])
    ur_b = np.einsum('ij,ij->i', bnd[:, 4:7], er_b)
    theta_b = bnd[:, 7]
    qn_b = bnd[:, 11]
    bc_t = bnd[:, 15].astype(int)
    svm_b = strs[:, 10]

    ex_b = analytical_hollow_sphere(rb, inp_params, coords=xyz_b)

    # Nós com temperatura livre (planos de simetria) e nós nas superfícies esféricas (r=a, r=b)
    tol_r = 1.0e-3 * (b - a)
    mask_inner = (bc_t == 0) & (np.abs(rb - a) < tol_r)
    mask_outer = (bc_t == 0) & (np.abs(rb - b) < tol_r)
    mask_sym_th = bc_t == 1

    # Fluxo radial de reação: em r=a (n = -e_r -> q_r = -q_n); em r=b (n = +e_r -> q_r = +q_n)
    qr_inner = -qn_b[mask_inner]
    qr_outer = +qn_b[mask_outer]
    qr_sph_num = np.concatenate([qr_inner, qr_outer])
    qr_sph_exa = np.concatenate([ex_b['q_r'][mask_inner], ex_b['q_r'][mask_outer]])

    # Erros L2 relativos no contorno
    err_ur_b = np.linalg.norm(ur_b - ex_b['u_r']) / np.linalg.norm(ex_b['u_r'])
    err_th_b = (
        np.linalg.norm(theta_b[mask_sym_th] - ex_b['theta'][mask_sym_th])
        / np.linalg.norm(ex_b['theta'][mask_sym_th])
        if np.any(mask_sym_th) else 0.0
    )
    err_qr_b = np.linalg.norm(qr_sph_num - qr_sph_exa) / np.linalg.norm(qr_sph_exa)
    err_srr_b = np.linalg.norm(srr_b - ex_b['sigma_rr']) / np.linalg.norm(ex_b['sigma_tt'])
    err_stt_b = np.linalg.norm(stt_b - ex_b['sigma_tt']) / np.linalg.norm(ex_b['sigma_tt'])
    err_svm_b = np.linalg.norm(svm_b - ex_b['sigma_vm']) / np.linalg.norm(ex_b['sigma_vm'])

    # --- 2. Pontos internos ---
    xyz_i = intr[:, 1:4]
    ri, er_i, srr_i, stt_i = _project_radial_and_tangential_stress(xyz_i, intr[:, 11:17])
    ur_i = np.einsum('ij,ij->i', intr[:, 4:7], er_i)
    theta_i = intr[:, 7]
    qr_i = np.einsum('ij,ij->i', intr[:, 8:11], er_i)
    svm_i = intr[:, 17]

    ex_i = analytical_hollow_sphere(ri, inp_params, coords=xyz_i)

    err_th_i = np.linalg.norm(theta_i - ex_i['theta']) / np.linalg.norm(ex_i['theta'])
    err_qr_i = np.linalg.norm(qr_i - ex_i['q_r']) / np.linalg.norm(ex_i['q_r'])
    err_ur_i = np.linalg.norm(ur_i - ex_i['u_r']) / np.linalg.norm(ex_i['u_r'])
    err_srr_i = np.linalg.norm(srr_i - ex_i['sigma_rr']) / np.linalg.norm(ex_i['sigma_tt'])
    err_stt_i = np.linalg.norm(stt_i - ex_i['sigma_tt']) / np.linalg.norm(ex_i['sigma_tt'])
    err_svm_i = np.linalg.norm(svm_i - ex_i['sigma_vm']) / np.linalg.norm(ex_i['sigma_vm'])

    # Erro L2 no tensor cartesiano completo 6 componentes dos pontos internos
    sig_cart_exa = np.column_stack([
        ex_i['sxx'], ex_i['syy'], ex_i['szz'], ex_i['sxy'], ex_i['syz'], ex_i['szx']
    ])
    err_scart_i = np.linalg.norm(intr[:, 11:17] - sig_cart_exa) / np.linalg.norm(sig_cart_exa)

    print("=" * 78)
    print(" VALIDAÇÃO ANALÍTICA 3D — ESFERA ESPESSA VAZADA (FOURIER–LAMÉ–TIMOSHENKO)")
    print("=" * 78)
    print(f"  Geometria : a = {a:.2f} m, b = {b:.2f} m | Theta_a = {inp_params['Theta_a']:.1f} K, "
          f"Theta_b = {inp_params['Theta_b']:.1f} K")
    print(f"  Nós de contorno: {len(rb)} | Pontos internos: {len(ri)}")
    print("-" * 78)
    print("  [CONTORNO — MEC 3D + Traction-Recovery]")
    print(f"    Erro L2 relativo theta(r) (simetria)        : {100.0 * err_th_b:.5f}%")
    print(f"    Erro L2 relativo q_r(a, b) (reação térmica) : {100.0 * err_qr_b:.5f}%")
    print(f"    Erro L2 relativo u_r(r) (todos os nós)      : {100.0 * err_ur_b:.5f}%")
    print(f"    Erro L2 normalizado sigma_rr(r)             : {100.0 * err_srr_b:.5f}%")
    print(f"    Erro L2 relativo sigma_tt(r)                : {100.0 * err_stt_b:.5f}%")
    print(f"    Erro L2 relativo von Mises sigma_vm(r)      : {100.0 * err_svm_b:.5f}%")
    print("-" * 78)
    print("  [PONTOS INTERNOS — Identidades Integrais 3D]")
    print(f"    Erro L2 relativo theta(r)                   : {100.0 * err_th_i:.5f}%")
    print(f"    Erro L2 relativo q_r(r)                     : {100.0 * err_qr_i:.5f}%")
    print(f"    Erro L2 relativo u_r(r)                     : {100.0 * err_ur_i:.5f}%")
    print(f"    Erro L2 normalizado sigma_rr(r)             : {100.0 * err_srr_i:.5f}%")
    print(f"    Erro L2 relativo sigma_tt(r)                : {100.0 * err_stt_i:.5f}%")
    print(f"    Erro L2 relativo von Mises sigma_vm(r)      : {100.0 * err_svm_i:.5f}%")
    print(f"    Erro L2 tensor cartesiano (6 componentes)   : {100.0 * err_scart_i:.5f}%")
    print("=" * 78)

    # --- 3. Painel 2x3 comparativo MEC 3D (contorno + internos) vs Analítica Exata ---
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.8))

    # (a) Temperatura theta(r) ~ 1/r
    ax = axes[0, 0]
    ax.plot(r_fine, ex_fine['theta'], 'k-', lw=2.0, label=r'Analítica Exata ($\propto 1/r$)')
    ax.scatter(rb[mask_sym_th], theta_b[mask_sym_th], s=22, alpha=0.55,
               facecolors='white', edgecolors='#1f5aa6', lw=1.0, label='Contorno (simetria)')
    ax.plot(ri, theta_i, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.plot([a, b], [inp_params['Theta_a'], inp_params['Theta_b']], 'bs', ms=6.0, label='CC prescrita ($r=a, b$)')
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Temperatura $\theta(r)$ (K)')
    ax.set_title(r'(a) Temperatura Estacionária $\theta(r)$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='best', fontsize=8.4)

    # (b) Fluxo de calor radial q_r(r) ~ 1/r^2
    ax = axes[0, 1]
    ax.plot(r_fine, ex_fine['q_r'], color='navy', lw=2.0, label=r'Analítica Exata ($\propto 1/r^2$)')
    ax.plot(ri, qr_i, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.plot(
        [a, b], [float(np.mean(qr_inner)), float(np.mean(qr_outer))],
        'g^', ms=7.5, label=r'Contorno ($\pm q_n$ médio em $r=a, b$)',
    )
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Fluxo radial $q_r(r)$ (W/m$^2$)')
    ax.set_title(r'(b) Fluxo de Calor Radial $q_r(r)$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='best', fontsize=8.4)

    # (c) Deslocamento radial u_r(r)
    ax = axes[0, 2]
    ax.plot(r_fine, ex_fine['u_r'] * 1e3, 'k-', lw=2.0, label='Analítica Exata 3D')
    ax.scatter(rb, ur_b * 1e3, s=18, alpha=0.45,
               facecolors='white', edgecolors='#1f5aa6', lw=0.9, label=f'Contorno ({len(rb)} nós)')
    ax.plot(ri, ur_i * 1e3, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Deslocamento radial $u_r(r)$ (mm)')
    ax.set_title(r'(c) Deslocamento Radial $u_r(r)$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='best', fontsize=8.4)

    # (d) Tensão radial sigma_rr(r)
    ax = axes[1, 0]
    ax.plot(r_fine, ex_fine['sigma_rr'], 'k-', lw=2.0, label=r'Analítica Exata $\sigma_{rr}(r)$')
    ax.scatter(rb, srr_b, s=18, alpha=0.45,
               facecolors='white', edgecolors='#1f5aa6', lw=0.9, label='Contorno (Traction-Recovery)')
    ax.plot(ri, srr_i, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.axhline(0.0, color='gray', lw=0.8, ls=':')
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Tensão radial $\sigma_{rr}(r)$ (MPa)')
    ax.set_title(r'(d) Tensão Radial $\sigma_{rr}(r)$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='best', fontsize=8.4)

    # (e) Tensões tangenciais sigma_tt(r) = sigma_pp(r)
    ax = axes[1, 1]
    ax.plot(r_fine, ex_fine['sigma_tt'], 'k-', lw=2.0, label=r'Analítica Exata $\sigma_{\vartheta\vartheta} = \sigma_{\varphi\varphi}$')
    ax.scatter(rb, stt_b, s=18, alpha=0.45,
               facecolors='white', edgecolors='#1f5aa6', lw=0.9, label='Contorno (Traction-Recovery)')
    ax.plot(ri, stt_i, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.axhline(0.0, color='gray', lw=0.8, ls=':')
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Tensão tangencial $\sigma_{\vartheta\vartheta}(r)$ (MPa)')
    ax.set_title(r'(e) Tensões Circunferenciais $\sigma_{\vartheta\vartheta} = \sigma_{\varphi\varphi}$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='best', fontsize=8.4)

    # (f) Tensão equivalente de von Mises sigma_vm(r) + resumo quantitativo de erros
    ax = axes[1, 2]
    ax.plot(r_fine, ex_fine['sigma_vm'], 'k-', lw=2.0, label=r'Analítica Exata $\sigma_{\mathrm{vm}}(r)$')
    ax.scatter(rb, svm_b, s=18, alpha=0.45,
               facecolors='white', edgecolors='#1f5aa6', lw=0.9, label='Contorno (Traction-Recovery)')
    ax.plot(ri, svm_i, 'ro', ms=5.0, mfc='none', mew=1.4, label='Pontos internos')
    ax.set_xlabel('Raio $r$ (m)')
    ax.set_ylabel(r'Tensão de von Mises $\sigma_{\mathrm{vm}}(r)$ (MPa)')
    ax.set_title(r'(f) Tensão Equivalente de von Mises $\sigma_{\mathrm{vm}}(r)$')
    ax.grid(True, linestyle='--', alpha=0.45)
    ax.legend(loc='upper right', fontsize=8.4)

    summary_txt = (
        "Erros Relativos $L_2$:\n"
        f"• $\\theta$ (int/bnd): {100*err_th_i:.3f}% / {100*err_th_b:.3f}%\n"
        f"• $q_r$ (int/bnd): {100*err_qr_i:.3f}% / {100*err_qr_b:.3f}%\n"
        f"• $u_r$ (int/bnd): {100*err_ur_i:.3f}% / {100*err_ur_b:.3f}%\n"
        f"• $\\sigma_{{rr}}$ (int/bnd): {100*err_srr_i:.3f}% / {100*err_srr_b:.3f}%\n"
        f"• $\\sigma_{{\\vartheta\\vartheta}}$ (int/bnd): {100*err_stt_i:.3f}% / {100*err_stt_b:.3f}%\n"
        f"• $\\sigma_{{\\mathrm{{vm}}}}$ (int/bnd): {100*err_svm_i:.3f}% / {100*err_svm_b:.3f}%"
    )
    ax.text(
        0.96, 0.05, summary_txt,
        transform=ax.transAxes, fontsize=8.1, va='bottom', ha='right',
        bbox=dict(boxstyle='round,pad=0.42', facecolor='#f8f9fa', edgecolor='#adb5bd', alpha=0.95),
    )

    fig.suptitle(
        f"Validação MEC 3D (THERMOSTATIC3D) — Esfera Espessa Vazada ($a={a:g}$ m, $b={b:g}$ m, "
        f"$\\Theta_a={inp_params['Theta_a']:g}$ K, $\\Theta_b={inp_params['Theta_b']:g}$ K, elementos quad9/tri6)",
        fontsize=12.8, y=1.01,
    )
    fig.tight_layout(pad=1.6)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Figura de validação analítica 3D salva em '{out_png}'.")

    return {
        'err_th_b': err_th_b, 'err_qr_b': err_qr_b, 'err_ur_b': err_ur_b,
        'err_srr_b': err_srr_b, 'err_stt_b': err_stt_b, 'err_svm_b': err_svm_b,
        'err_th_i': err_th_i, 'err_qr_i': err_qr_i, 'err_ur_i': err_ur_i,
        'err_srr_i': err_srr_i, 'err_stt_i': err_stt_i, 'err_svm_i': err_svm_i,
        'err_scart_i': err_scart_i,
    }


def main():
    inp_params = input_data.input_data()
    bnd = _load_table('bound_results.dat')
    strs = _load_table('stresses.dat')
    intr = _load_table('internal_points.dat')

    if bnd.size == 0 or strs.size == 0:
        raise FileNotFoundError(
            "Arquivos 'bound_results.dat' ou 'stresses.dat' não encontrados. "
            "Execute primeiro o solver Fortran 'thermostatic3d'."
        )

    plot_general_results_3d(bnd, strs, intr, out_png='campos_termoelasticos_3d.png')

    if inp_params.get('compare_analytical', False) and intr.size > 0:
        plot_hollow_sphere_validation(bnd, strs, intr, inp_params, out_png='validacao_esfera_3d.png')


if __name__ == '__main__':
    main()
