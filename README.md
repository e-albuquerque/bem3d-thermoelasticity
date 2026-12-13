# THERMOSTATIC3D — Termoelastoestática Linear 3D pelo Método dos Elementos de Contorno (MEC)

Projeto didático independente em **Fortran Moderno (Fortran 2008 + OpenMP + LAPACK)** integrado a um pipeline completo em **Python + Gmsh** para o ensino e a simulação numérica de problemas tridimensionais estacionários de **Termoelastoestática Linear Isotrópica** pelo **Método dos Elementos de Contorno (MEC / BEM)** com elementos isoparamétricos quadráticos de superfície (**`quad9`** e **`tri6`**), formulado integralmente em variáveis reais de precisão dupla (`real64`) **sem integrais de domínio**.

Baseado nas formulações clássicas de **Rizzo & Shippy (1977)**, **Brebbia, Telles & Wrobel (1984)**, **Aliabadi (2002, Cap. 4)**, **Gao & Davies (2002)** e **Timoshenko & Goodier (1970, Cap. 14)**, este repositório reúne:
- Formulação puramente de contorno em 3D que transforma exatamente a integral volumétrica térmica em integrais sobre $\Gamma$ via núcleos $P_i^{\ast}$ e $Q_i^{\ast}$ de **Rizzo & Shippy** (sem logaritmos e sem termos livres adicionais);
- Suporte nativo a malhas puras ou mistas de elementos isoparamétricos quadráticos curvos **`quad9`** (quadriláteros Lagrangeanos biquadráticos de 9 nós) e **`tri6`** (triângulos quadráticos de 6 nós), com orientação automática das normais externas em domínios simplesmente ou multiplamente conexos;
- Regularização singular exata por subdivisão em subtriângulos e transformação polar de **Lachat–Watson**, blocos diagonais $\mathbf{H}_{ii}$ determinados pela condição de translação de corpo rígido 3D e temperatura constante, e refinamento automático em elementos quase-singulares;
- Recuperação de tensões no contorno pelo método **Traction-Recovery 3D** generalizado para a lei constitutiva de **Duhamel–Neumann** (incluindo a parcela térmica $-\gamma_t \theta \delta_{ij}$), cálculo exato das tensões principais ($\sigma_1 \ge \sigma_2 \ge \sigma_3$) via fórmula de Cardano e tensão equivalente de von Mises $\sigma_{\mathrm{vm}}$;
- Identidades integrais 3D com quadratura adaptativa de alta ordem nos pontos internos para deslocamentos $(u_x, u_y, u_z)$, temperatura $\theta$, vetor fluxo de calor $(q_x, q_y, q_z)$ e tensor completo de tensões de Cauchy $(\sigma_{xx}, \sigma_{yy}, \sigma_{zz}, \sigma_{xy}, \sigma_{yz}, \sigma_{zx})$;
- Escalonamento físico por $G$ e $k_t$, equilibração bilateral linha/coluna por norma infinito, tratamento ortogonal automático dos até **6 modos de corpo rígido 3D** (para problemas de tração pura sem vínculos suficientes) e solução via **LAPACK (`DGESV`)** com paralelismo **OpenMP**;
- Benchmark analítico clássico 3D no **oitante simétrico de uma esfera espessa vazada** ($a \le r \le b$, malha curva mista `quad9` + `tri6`) e caderno interativo completo (`RunCodes.ipynb`).

---

## Sumário

1. [Formulação Teórica da Termoelastoestática 3D pelo MEC](#1-formulação-teórica-da-termoelastoestática-3d-pelo-mec)
2. [Elementos Isoparamétricos `quad9` / `tri6`, Quadratura Polar e *Traction-Recovery* 3D](#2-elementos-isoparamétricos-quad9--tri6-quadratura-polar-e-traction-recovery-3d)
3. [Estrutura do Repositório e Arquitetura Modular (`thermostatic3d.f90`)](#3-estrutura-do-repositório-e-arquitetura-modular-thermostatic3df90)
4. [Pré-requisitos e Configuração do Ambiente](#4-pré-requisitos-e-configuração-do-ambiente)
5. [Como Compilar e Executar o Solver](#5-como-compilar-e-executar-o-solver)
6. [Como Criar Novos Exemplos 3D no Gmsh](#6-como-criar-novos-exemplos-3d-no-gmsh)
7. [Validação Analítica 3D (Esfera Espessa Vazada) e Análise dos Resultados](#7-validação-analítica-3d-esfera-espessa-vazada-e-análise-dos-resultados)
8. [Uso Interativo via Jupyter Notebook (`RunCodes.ipynb`)](#8-uso-interativo-via-jupyter-notebook-runcodesipynb)
9. [Referências Bibliográficas](#9-referências-bibliográficas)

---

## 1. Formulação Teórica da Termoelastoestática 3D pelo MEC

### 1.1 Equações Constitutivas e Governantes em Regime Estacionário

Considere um sólido elástico linear, isotrópico e homogêneo ocupando um domínio $\Omega \subset \mathbb{R}^3$ limitado pela superfície $\Gamma$ com vetor normal unitário externo $\mathbf{n} = (n_1, n_2, n_3)$, em regime estacionário e na ausência de forças de corpo e de geração interna de calor.

A partir das propriedades físicas isotrópicas de entrada — módulo de cisalhamento $G$ ($\mu > 0$), coeficiente de Poisson $\nu$ ($-1 < \nu < 0{,}5$), condutividade térmica $k_t > 0$ e coeficiente de dilatação térmica linear $\alpha_t$ — calculam-se automaticamente o módulo de Young $E$, a primeira constante de Lamé $\lambda$, o módulo termoelástico $\gamma_t$ e o fator de acoplamento de contorno $\beta_t$:

$$
E = 2G(1 + \nu), \qquad \lambda = \frac{2G\nu}{1 - 2\nu}, \qquad \gamma_t = (3\lambda + 2G)\alpha_t = \frac{2G(1 + \nu)}{1 - 2\nu}\alpha_t, \qquad \beta_t = \frac{\gamma_t}{\lambda + 2G} = \frac{1 + \nu}{1 - \nu}\alpha_t
$$

As relações constitutivas de **Duhamel–Neumann** ($i, j, k \in \lbrace 1, 2, 3 \rbrace$) e a lei de condução de calor de **Fourier** escrevem-se:

$$
\sigma_{ij} = \lambda u_{k,k} \delta_{ij} + G\left(u_{i,j} + u_{j,i}\right) - \gamma_t \theta \delta_{ij}, \qquad q_i = -k_t \theta_{,i}
$$

onde $\theta = T - T_0$ representa a variação estacionária de temperatura em relação ao estado natural livre de tensões. As equações governantes de condução estacionária (**Laplace 3D**) e de equilíbrio termoelástico (**Navier–Duhamel–Neumann 3D**) são:

$$
k_t \theta_{,jj} = 0
$$

$$
G u_{i,jj} + (\lambda + G) u_{j,ji} - \gamma_t \theta_{,i} = 0 \qquad (i = 1, 2, 3)
$$

Sobre o contorno $\Gamma$, definem-se as **trações termoelásticas totais** $t_i$ (já incorporando a parcela térmica $-\gamma_t \theta n_i$) e o **fluxo de calor normal externo** $q_n$:

$$
t_i = \sigma_{ij} n_j = \lambda u_{k,k} n_i + G\left(u_{i,j} + u_{j,i}\right)n_j - \gamma_t \theta n_i, \qquad q_n = \mathbf{q}\cdot\mathbf{n} = -k_t\frac{\partial \theta}{\partial n}
$$

### 1.2 Transformação de Domínio ao Contorno de Rizzo & Shippy (1977) em 3D

Aplicando o teorema de reciprocidade de Betti entre o campo termoelástico $(u_j, \theta, \sigma_{jk})$ e a solução fundamental isotérmica 3D de **Kelvin** $(U_{ij}^{\ast}, T_{ij}^{\ast})$ para uma força concentrada unitária aplicada no ponto fonte $\boldsymbol{\xi} = (\xi_1, \xi_2, \xi_3)$, surge inicialmente uma integral de volume térmica:

$$
c_{ij}(\boldsymbol{\xi}) u_j(\boldsymbol{\xi}) + \int_{\Gamma} T_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) u_j(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma = \int_{\Gamma} U_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) t_j(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma + \gamma_t \int_{\Omega} U_{ik,k}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) \theta(\mathbf{x}) \mspace{3mu} \mathrm{d}\Omega
$$

Sejam $\mathbf{r} = \mathbf{x} - \boldsymbol{\xi}$, $r = \lVert \mathbf{x} - \boldsymbol{\xi} \rVert$, $r_{,i} = r_i / r$ e $\partial r / \partial n = r_{,k} n_k$. Em 3D, a divergência da solução fundamental de Kelvin vale:

$$
\gamma_t U_{ik,k}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\beta_t}{4\pi}\frac{r_{,i}}{r^2}
$$

Introduzindo o potencial auxiliar harmônico-biarmônico 3D de **Rizzo & Shippy**:

$$
\Psi_i(\boldsymbol{\xi}, \mathbf{x}) = \frac{\beta_t}{8\pi} r_{,i}, \qquad \nabla_{\mathbf{x}}^2 \Psi_i(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\beta_t}{4\pi}\frac{r_{,i}}{r^2} = \gamma_t U_{ik,k}^{\ast}(\boldsymbol{\xi}, \mathbf{x})
$$

e aplicando a segunda identidade de Green sobre $\Omega \setminus B_{\varepsilon}(\boldsymbol{\xi})$ com $\nabla^2 \theta = 0$ e $\partial \theta / \partial n = -q_n / k_t$, verifica-se que sobre a esfera infinitesimal $\partial B_{\varepsilon}$ tem-se $\partial \Psi_i / \partial n_{\varepsilon} \equiv 0$ e $\lVert \Psi_i \rVert = O(1)$, de modo que o limite $\varepsilon \to 0$ **não produz nenhum termo livre adicional** (nem no interior, nem em superfícies suaves, nem em arestas ou vértices). A integral de domínio reduz-se exatamente a integrais de superfície sobre $\Gamma$:

$$
\gamma_t \int_{\Omega} U_{ik,k}^{\ast} \theta \mspace{3mu} \mathrm{d}\Omega = \int_{\Gamma} \frac{\partial \Psi_i}{\partial n} \theta \mspace{3mu} \mathrm{d}\Gamma + \int_{\Gamma} \frac{\Psi_i}{k_t} q_n \mspace{3mu} \mathrm{d}\Gamma
$$

### 1.3 Equação Integral de Contorno Acoplada $4 \times 4$ e Soluções Fundamentais 3D

Agrupando os **4 graus de liberdade reais** por nó de contorno — variáveis primárias nodais contínuas $\mathbf{u} = [u_x, u_y, u_z, \theta]^T$ e variáveis secundárias locais por elemento $\mathbf{t} = [t_x, t_y, t_z, q_n]^T$ (suportando descontinuidades de tração e fluxo em arestas e quinas 3D) — obtém-se a Equação Integral de Contorno acoplada:

$$
\mathbf{c}(\boldsymbol{\xi}) \mathbf{u}(\boldsymbol{\xi}) + \int_{\Gamma} \mathbf{T}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) \mathbf{u}(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x}) = \int_{\Gamma} \mathbf{U}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) \mathbf{t}(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x})
$$

com núcleos reais $4 \times 4$ dados para $i, j \in \lbrace 1, 2, 3 \rbrace$ (e $U_{4j}^{\ast} = T_{4j}^{\ast} = 0$):

**Bloco 1 — Elastoestática 3D de Kelvin ($3 \times 3$):**

$$
U_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{1}{16\pi G(1 - \nu) r}\left[(3 - 4\nu)\delta_{ij} + r_{,i} r_{,j}\right]
$$

$$
T_{ij}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{1}{8\pi(1 - \nu) r^2}\left\lbrace \frac{\partial r}{\partial n}\left[(1 - 2\nu)\delta_{ij} + 3 r_{,i} r_{,j}\right] + (1 - 2\nu)\left(n_i r_{,j} - n_j r_{,i}\right)\right\rbrace
$$

**Bloco 2 — Acoplamento termoelástico 3D de Rizzo & Shippy ($3 \times 1$):**

$$
U_{i4}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = P_i^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{\beta_t}{8\pi k_t} r_{,i}, \qquad T_{i4}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = Q_i^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\beta_t}{8\pi r}\left(n_i - r_{,i}\frac{\partial r}{\partial n}\right)
$$

**Bloco 3 — Condução térmica 3D de Laplace ($1 \times 1$, consistente com $q_n = -k_t \partial \theta / \partial n$):**

$$
U_{44}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{1}{4\pi k_t r}, \qquad T_{44}^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{1}{4\pi r^2}\frac{\partial r}{\partial n}
$$

### 1.4 Identidades Integrais 3D para Fluxo de Calor e Tensões nos Pontos Internos

Para qualquer ponto interno $\boldsymbol{\xi} \in \Omega$ ($\mathbf{c}(\boldsymbol{\xi}) = \mathbf{I}$), a diferenciação exata sob o sinal da integral em relação às coordenadas do ponto fonte $\xi_l$ fornece o vetor fluxo de calor interno $q_l(\boldsymbol{\xi}) = -k_t \partial \theta / \partial \xi_l$:

$$
q_l(\boldsymbol{\xi}) = \int_{\Gamma} \frac{r_{,l}}{4\pi r^2} q_n(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma - \int_{\Gamma} \frac{k_t}{4\pi r^3}\left(3 r_{,l}\frac{\partial r}{\partial n} - n_l\right)\theta(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma
$$

e o tensor completo de tensões termoelásticas totais $\sigma_{ij}(\boldsymbol{\xi})$ (identidade de Somigliana combinada às derivadas dos núcleos de Rizzo–Shippy e ao termo livre constitutivo de Duhamel–Neumann $-\gamma_t \theta(\boldsymbol{\xi})\delta_{ij}$):

$$
\sigma_{ij}(\boldsymbol{\xi}) = \int_{\Gamma} D_{kij}^{\ast} t_k \mspace{3mu} \mathrm{d}\Gamma - \int_{\Gamma} S_{kij}^{\ast} u_k \mspace{3mu} \mathrm{d}\Gamma + \int_{\Gamma} D_{ij}^{\theta,\ast} q_n \mspace{3mu} \mathrm{d}\Gamma - \int_{\Gamma} S_{ij}^{\theta,\ast} \theta \mspace{3mu} \mathrm{d}\Gamma - \gamma_t \theta(\boldsymbol{\xi}) \delta_{ij}
$$

onde os núcleos térmicos de tensão $D_{ij}^{\theta,\ast}$ e $S_{ij}^{\theta,\ast}$ valem:

$$
D_{ij}^{\theta,\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\gamma_t}{8\pi k_t(1 - \nu) r}\left[\delta_{ij} - (1 - 2\nu) r_{,i} r_{,j}\right]
$$

$$
S_{ij}^{\theta,\ast}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{\gamma_t}{8\pi(1 - \nu) r^2}\left[\frac{\partial r}{\partial n} \delta_{ij} + (1 - 2\nu)\left(n_i r_{,j} + r_{,i} n_j - 3 r_{,i} r_{,j}\frac{\partial r}{\partial n}\right)\right]
$$

---

## 2. Elementos Isoparamétricos `quad9` / `tri6`, Quadratura Polar e *Traction-Recovery* 3D

### 2.1 Elementos Quadráticos de Superfície e Convenção de Ordenação Nodal

Seguindo exatamente o padrão dos projetos 3D de referência (`potential3D` e `BEM3D_elastostatic`), a superfície $\Gamma$ é discretizada por elementos isoparamétricos quadráticos curvos:
- **Quadrilátero Lagrangeano biquadrático de 9 nós (`quad9`)** em $[-1, 1]^2$:
  - Ordenação anti-horária do MEC: vértices nos nós locais `1, 3, 5, 7`, pontos médios das arestas em `2, 4, 6, 8` e nó central em `9`;
  - Permutação automática a partir da ordenação do Gmsh em `preproc.py`: `[0, 4, 1, 5, 2, 6, 3, 7, 8]`.
- **Triângulo quadrático de 6 nós (`tri6`)** em coordenadas de área $(\xi_1, \xi_2, \xi_3 = 1 - \xi_1 - \xi_2)$:
  - Vértices nos nós locais `1, 2, 3` e pontos médios das arestas `1-2`, `2-3`, `3-1` nos nós `4, 5, 6` (compatível diretamente com o Gmsh).

### 2.2 Integração Regular, Quase-Singular e Polar de Lachat–Watson

- **Elementos regulares distantes**: quadratura de Gauss–Legendre $6 \times 6$ (36 pontos) em `quad9` e quadratura mista Gauss–Legendre / Gauss–Jacobi $4 \times 4$ (16 pontos) em `tri6`, pré-calculada em paralelo com OpenMP (`bem_geometry`).
- **Elementos vizinhos quase-singulares**: comutação automática para quadratura de alta ordem $12 \times 12$ (Gauss–Legendre em `quad9` e mapeamento de Duffy em `tri6`) quando a distância do ponto fonte ao centróide do elemento satisfaz $d \le 3 R_{\mathrm{elem}}$. Nos pontos internos, utiliza-se quadratura adaptativa $32 \times 32$ para elementos próximos.
- **Elementos singulares ($\boldsymbol{\xi} \in \Gamma_e$)**: o domínio intrínseco é subdividido em subtriângulos irradiando do nó singular (2, 3 ou 4 subtriângulos em `quad9`; 1 ou 2 em `tri6`) e integrado pela **transformação polar / quadrilátero colapsado de Lachat–Watson** ($8 \times 8$ pontos de Gauss por subtriângulo). O fator Jacobiano polar $O(r)$ cancela analiticamente todas as singularidades fracas $O(1/r)$ de $U_{ij}^{\ast}$, $U_{44}^{\ast}$ e $Q_i^{\ast}$ (inclusive para `k = local_node`!) e regulariza $P_i^{\ast} = O(1)$.
- **Blocos diagonais fortemente singulares de $[\mathbf{H}]$**: os blocos $3 \times 3$ mecânicos e $1 \times 1$ térmico na diagonal $(i, i)$ são obtidos simultaneamente com os coeficientes de salto geométrico $\mathbf{c}(\boldsymbol{\xi}_i)$ pela **condição de translação de corpo rígido 3D** e pela **condição de temperatura uniforme** (com correção automática $+1$ na diagonal para domínios externos ilimitados).

Para domínios internos limitados, esses blocos diagonais escrevem-se diretamente como:

$$
\mathbf{H}_{\mathrm{mec}}^{ii} = -\sum_{j \neq i} \mathbf{H}_{\mathrm{mec}}^{ij}, \qquad H_{44}^{ii} = -\sum_{j \neq i} H_{44}^{ij}
$$

### 2.3 Recuperação de Tensões no Contorno (*Traction-Recovery 3D* Termoelástico)

Em cada nó local $k$ de um elemento de contorno, constrói-se a tríade ortonormal local $(\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3 = \mathbf{n})$ (matriz $\mathbf{L}$) e a matriz de transformação superficial $\mathbf{C}_L$ (Gao & Davies, 2002). As componentes fora do plano vêm diretamente da fórmula de Cauchy aplicada à tração termoelástica total local $\mathbf{t}' = \mathbf{L}\mathbf{t}$:

$$
\sigma'_{13} = \sigma'_{31} = t'_1, \qquad \sigma'_{23} = \sigma'_{32} = t'_2, \qquad \sigma'_{33} = t'_3
$$

A partir das deformações no plano tangente $(\varepsilon'_{11}, \varepsilon'_{22}, \varepsilon'_{12})$ obtidas pelas derivadas superficiais dos deslocamentos $\mathbf{u}' = \mathbf{L}\mathbf{u}$, elimina-se $\varepsilon'_{33}$ na lei 3D de **Duhamel–Neumann**, resultando nas tensões tangenciais locais:

$$
\sigma'_{11} = \frac{2G}{1 - \nu}\varepsilon'_{11} + \frac{2G\nu}{1 - \nu}\varepsilon'_{22} + \frac{\nu}{1 - \nu}\sigma'_{33} - \frac{E\alpha_t}{1 - \nu}\theta
$$

$$
\sigma'_{22} = \frac{2G}{1 - \nu}\varepsilon'_{22} + \frac{2G\nu}{1 - \nu}\varepsilon'_{11} + \frac{\nu}{1 - \nu}\sigma'_{33} - \frac{E\alpha_t}{1 - \nu}\theta, \qquad \sigma'_{12} = 2G\varepsilon'_{12}
$$

Por fim, o tensor local é rotacionado de volta às coordenadas globais ($\boldsymbol{\sigma} = \mathbf{L}^T \boldsymbol{\sigma}' \mathbf{L}$, ordenação de Cauchy `1=xx, 2=yy, 3=zz, 4=xy, 5=yz, 6=zx`), mediado sobre todos os elementos incidentes no nó, e diagonalizado analiticamente (Cardano) para obter as tensões principais $\sigma_1 \ge \sigma_2 \ge \sigma_3$ e a tensão equivalente de von Mises $\sigma_{\mathrm{vm}}$.

---

## 3. Estrutura do Repositório e Arquitetura Modular (`thermostatic3d.f90`)

| Arquivo | Função no Projeto |
| :--- | :--- |
| `thermostatic3d.f90` | Solver didático do MEC 3D termoelastoestático em Fortran 2008 (`real64` + OpenMP + LAPACK `DGESV`). |
| `Makefile` | Automação multiplataforma de compilação (`all`, `debug`, `serial`, `run`, `clean`, `info`). |
| `esfera.geo` | Geometria 3D padrão (oitante de esfera espessa vazada $a \le r \le b$, malha curva mista `quad9` + `tri6`). |
| `input_data.py` | **Arquivo central de configuração** (material 3D, condições de contorno por `Physical Surface` e pontos internos). |
| `gen_mesh.py` | Gera automaticamente a malha superficial quadrática `.msh` via API Python do Gmsh. |
| `preproc.py` | Lê o `.msh`, reordena `quad9`/`tri6`, orienta automaticamente as normais externas (BFS + volume orientado), grava `thermostatic3d.dat` e salva `malha_3d_cc.png`. |
| `posproc.py` | Lê `bound_results.dat`, `stresses.dat` e `internal_points.dat`, gera `campos_termoelasticos_3d.png` e valida contra a solução analítica 3D em `validacao_esfera_3d.png`. |
| `flowchart.py` | Gera o fluxograma da arquitetura modular do solver (`diagrama_graphviz.png`). |
| `RunCodes.ipynb` | Caderno Jupyter interativo executando todo o fluxo de ponta a ponta com tabelas e figuras embutidas. |
| `requirements.txt` | Dependências Python (`numpy`, `matplotlib`, `meshio`, `gmsh`, `graphviz`, `ipykernel`, `nbclient`, `nbformat`). |

O código-fonte `thermostatic3d.f90` organiza-se em **8 módulos independentes** (sem `COMMON` blocks nem `GO TO`, alocação 100% dinâmica e compilação limpa sem avisos sob `-std=f2008 -Wall -Wextra`):

1. **`bem_constants`**: tipo `dp => real64`, constantes matemáticas e regras de quadratura em 17 dígitos (`GAUSS_QUAD_PTS/WTS(6)`, `GAUSS_TRI_RR/SS/WTS_I/J(4)`, `GAUSS_POLAR_PTS/WTS(8)`, `GAUSS_NEAR_PTS/WTS(12)`).
2. **`bem_types`**: tipos derivados `bem_model_t` e `elem_gauss_data_t`, inicialização/validação constitutiva (`init_material_constants`) e desalocação explícita (`free_bem_model`).
3. **`bem_geometry`**: `eval_shape_functions`, `surface_point_and_normal` e pré-cálculo paralelo `precompute_elements_gauss`.
4. **`bem_kernels`**: `fundamental_solution_laplace_3d`, `fundamental_solution_thermoelastic_3d`, `integrate_regular_element`, `integrate_polar_subtriangle` e `integrate_singular_element`.
5. **`bem_assembly`**: `assemble_hg_matrices` (OpenMP) e `apply_boundary_conditions` (escalonamento físico por `rge` e `kt`).
6. **`bem_solver`**: `solve_linear_system_lapack` (equilibração bilateral + `DGESV`) e `solve_thermoelastic_system_3d` (detecção espectral via matriz de Gram $6 \times 6$ e imposição ortogonal de multiplicadores de Lagrange para problemas de tração pura com até 6 modos de corpo rígido 3D).
7. **`bem_stress`**: `shape_deriv_lagrange`, `axes_cos_lagrange`, `boundary_stresses_elem`, `calc_principal_and_vm`, `compute_boundary_stresses` e `compute_internal_points`.
8. **`bem_io_and_postproc`**: `read_input_file`, `recover_fields_and_internal_points`, `write_results` (incluindo verificação integral de equilíbrio global de forças, momentos e balanço térmico líquido), `output_boundary_stresses` e `output_internal_points`.

![Arquitetura Modular do THERMOSTATIC3D](diagrama_graphviz.png)

---

## 4. Pré-requisitos e Configuração do Ambiente

### 4.1 Compilador Fortran e Ferramentas Nativas
- **`gfortran`** (Fortran 2008 + OpenMP)
- **Bibliotecas `LAPACK` e `BLAS`**
- **GNU Make** (`mingw32-make` no Windows / `make` no Linux e macOS)
- **Graphviz** (`dot`, utilizado por `flowchart.py`)

**No Windows (MSYS2 UCRT64):**
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-lapack mingw-w64-ucrt-x86_64-make mingw-w64-ucrt-x86_64-graphviz
```

**No Ubuntu / Debian / Google Colab:**
```bash
sudo apt-get update && sudo apt-get install -y gfortran liblapack-dev libblas-dev make graphviz
```

### 4.2 Ambiente Virtual Python (`.venv`)

**Windows (PowerShell):**
```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

**Linux / macOS:**
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

---

## 5. Como Compilar e Executar o Solver

### Fluxo Completo via Terminal

**Windows (PowerShell):**
```powershell
# 1. Gerar fluxograma, malha 3D quadrática e arquivo de entrada thermostatic3d.dat
.\.venv\Scripts\python.exe flowchart.py
.\.venv\Scripts\python.exe gen_mesh.py
.\.venv\Scripts\python.exe preproc.py

# 2. Compilar e executar o solver Fortran 2008 (OpenMP + LAPACK)
mingw32-make run

# 3. Pós-processar resultados e gerar figuras em alta resolução
.\.venv\Scripts\python.exe posproc.py
```

**Linux / macOS:**
```bash
python flowchart.py && python gen_mesh.py && python preproc.py
make run
python posproc.py
```

Outros alvos úteis do `Makefile`:
- `mingw32-make run THREADS=4` — define o número de threads OpenMP;
- `mingw32-make debug` — compila com verificações de limites de array e exceções FPE (`-fcheck=all -ffpe-trap=invalid,zero,overflow`);
- `mingw32-make serial` — compila sem OpenMP para comparação de desempenho;
- `mingw32-make clean` — remove executável, `.o` e `.mod`.

### Arquivos de Saída Gerados pelo `thermostatic3d`

| Arquivo | Conteúdo |
| :--- | :--- |
| `saidaTermoEstatica3D.dat` | Relatório completo: eco dos dados, balanço global ($\int \mathbf{t} \mspace{3mu} \mathrm{d}\Gamma$, $\int \mathbf{x}\times\mathbf{t} \mspace{3mu} \mathrm{d}\Gamma$, $\int q_n \mspace{3mu} \mathrm{d}\Gamma$), deslocamentos/temperaturas nodais, trações/fluxos por elemento, tensões no contorno e todos os campos nos pontos internos. |
| `bound_results.dat` | Tabela por nó de contorno (`NODE, X, Y, Z, UX, UY, UZ, THETA, TX, TY, TZ, QN, BC_X, BC_Y, BC_Z, BC_T`). |
| `stresses.dat` | Tensões nodais no contorno via *Traction-Recovery 3D* (`NODE, X, Y, Z, SXX, SYY, SZZ, SXY, SYZ, SZX, SVM, S1, S2, S3, THETA`). |
| `internal_points.dat` | Campos completos nos pontos internos (`PT, X, Y, Z, UX, UY, UZ, THETA, QX, QY, QZ, SXX..SZX, SVM, S1, S2, S3`). |

---

## 6. Como Criar Novos Exemplos 3D no Gmsh

A filosofia didática do projeto garante que, para simular **qualquer outra geometria 3D** (cubos confinados, placas espessas com furo central, vasos cilíndricos, cavidades esféricas em blocos), basta editar apenas **dois arquivos**:

1. **Arquivo de geometria `.geo` no Gmsh:**
   - Defina o volume sólido 3D e nomeie todas as faces de contorno com `Physical Surface("nome_face", tag) = {...};`;
   - Configure elementos superficiais quadráticos completos (`Mesh.ElementOrder = 2; Mesh.SecondOrderLinear = 0;`) usando `quad9` (`Recombine Surface` + `Transfinite Surface`) e/ou `tri6` (malhas puras ou mistas conformes).
2. **Arquivo `input_data.py`:**
   - Altere `file_name` para o nome do novo `.geo`;
   - Informe `G`, `nu`, `k_t`, `alpha_t`;
   - Associe a cada `Physical Surface` no dicionário `bound_cond` os 4 pares `(type_*, value_*)`:
     - Mecânicos (`x, y, z`): `0` = deslocamento $u_d$ prescrito, `1` = tração termoelástica total $t_d$ prescrita;
     - Térmico (`t`): `0` = temperatura $\theta$ prescrita, `1` = fluxo normal externo $q_n$ prescrito (`0.0` para face adiabática);
   - Defina a lista `int_points = [[x1, y1, z1], ...]` com os pontos estritamente internos de interesse e ajuste `compare_analytical = False` (caso o novo problema não seja a esfera vazada).

*Observação:* `preproc.py` verifica automaticamente se a superfície é fechada e orienta todas as normais para fora do sólido (inclusive em domínios com furos ou cavidades internas); e `bem_solver` trata automaticamente problemas de tração pura sem apoios suficientes impondo ortogonalidade aos modos livres de corpo rígido 3D.

---

## 7. Validação Analítica 3D (Esfera Espessa Vazada) e Análise dos Resultados

### 7.1 Solução Analítica Fechada (Timoshenko & Goodier, 1970, Cap. 14)

O benchmark padrão considera o oitante simétrico ($x, y, z \ge 0$) de uma esfera espessa vazada de raio interno $a = 1{,}0 \mspace{3mu} \mathrm{m}$ e raio externo $b = 2{,}0 \mspace{3mu} \mathrm{m}$, em aço isotrópico ($G = 80 \mspace{3mu} 000 \mspace{3mu} \mathrm{MPa}$, $E = 200 \mspace{3mu} 000 \mspace{3mu} \mathrm{MPa}$, $\nu = 0{,}25$, $k_t = 50 \mspace{3mu} \mathrm{W/(m\cdot K)}$, $\alpha_t = 1{,}2\times 10^{-5} \mspace{3mu} \mathrm{K}^{-1}$), livre de trações em $r = a$ e $r = b$, com $\Theta_a = 100 \mspace{3mu} \mathrm{K}$, $\Theta_b = 0 \mspace{3mu} \mathrm{K}$ e simetria lisa/adiabática nos planos coordenados $x=0$, $y=0$ e $z=0$.

Com $\Delta\Theta = \Theta_a - \Theta_b$, $C_1 = \frac{b\Theta_b - a\Theta_a}{b - a}$, $C_2 = \frac{ab\Delta\Theta}{b - a}$ e $I(r) = \int_a^r \theta(\rho)\rho^2 \mspace{3mu} \mathrm{d}\rho = C_1\frac{r^3 - a^3}{3} + C_2\frac{r^2 - a^2}{2}$, a solução exata 3D é:

$$
\theta(r) = C_1 + \frac{C_2}{r}, \qquad q_r(r) = \frac{k_t a b \Delta\Theta}{(b - a) r^2}
$$

$$
u_r(r) = \frac{\beta_t}{r^2}I(r) + \frac{\alpha_t}{1 - \nu}\left[2(1 - 2\nu)r + (1 + \nu)\frac{a^3}{r^2}\right]\frac{I(b)}{b^3 - a^3}
$$

$$
\sigma_{rr}(r) = \frac{E\alpha_t\Delta\Theta}{1 - \nu}\frac{ab}{b^3 - a^3}\left[(a + b) - \frac{a^2 + ab + b^2}{r} + \frac{a^2 b^2}{r^3}\right]
$$

$$
\sigma_{\vartheta\vartheta}(r) = \sigma_{\varphi\varphi}(r) = \frac{E\alpha_t\Delta\Theta}{1 - \nu}\frac{ab}{b^3 - a^3}\left[(a + b) - \frac{a^2 + ab + b^2}{2r} - \frac{a^2 b^2}{2r^3}\right]
$$

$$
\sigma_{ij}(\mathbf{x}) = \sigma_{\vartheta\vartheta}(r) \delta_{ij} + \left(\sigma_{rr}(r) - \sigma_{\vartheta\vartheta}(r)\right)\frac{x_i x_j}{r^2}, \qquad \sigma_{\mathrm{vm}}(r) = \lvert \sigma_{\vartheta\vartheta}(r) - \sigma_{rr}(r) \rvert
$$

### 7.2 Malha Curva Mista (`quad9` + `tri6`) e Campos Termoelásticos 3D

A malha padrão gerada por `esfera.geo` possui **542 nós** e **180 elementos quadráticos** (**90 `quad9`** nos planos de simetria com progressão radial suave concentrada junto à parede quente $r = a$, e **90 `tri6`** nas faces esféricas `inner` e `outer`), totalizando **2 168 GDL** resolvidos em **~1,7 s** (8 threads OpenMP):

![Malha 3D Quadrática e Pontos Internos](malha_3d_cc.png)

Os campos globais 3D no contorno e no domínio (deformada ampliada colorida por $\theta$, fluxo interno $\mathbf{q}$, mapa 3D de $\sigma_{\mathrm{vm}}$ e tensor completo de Cauchy nos 19 pontos internos ao longo da direção oblíqua $\vartheta = 52^{\circ}, \varphi = 37^{\circ}$) são exibidos em `campos_termoelasticos_3d.png`:

![Campos Termoelastoestáticos 3D](campos_termoelasticos_3d.png)

### 7.3 Precisão Numérica e Verificação por Testes Unitários

A comparação direta contra a solução analítica exata 3D da esfera vazada (`validacao_esfera_3d.png`) mostra excelente concordância física e numérica:

| Grandeza Física | Erro Relativo $L_2$ — Pontos Internos | Erro Relativo $L_2$ — Contorno (542 nós) |
| :--- | :---: | :---: |
| Temperatura estacionária $\theta(r)$ | `0,0075 %` | `0,0083 %` (planos de simetria) |
| Fluxo de calor radial $q_r(r)$ | `0,0084 %` | `0,0085 %` (reação em $r = a, b$) |
| Deslocamento radial $u_r(r)$ | `0,0025 %` | `0,0171 %` |
| Tensão radial $\sigma_{rr}(r)$ (norm. por $\lVert\sigma_{\vartheta\vartheta}\rVert$) | `0,0110 %` | `1,3383 %` (*Traction-Recovery*) |
| Tensão circunferencial $\sigma_{\vartheta\vartheta}(r)$ | `0,0284 %` | `0,6400 %` (*Traction-Recovery*) |
| Tensão equivalente de von Mises $\sigma_{\mathrm{vm}}(r)$ | `0,0361 %` | `1,2304 %` (*Traction-Recovery*) |
| Tensor cartesiano completo (6 componentes) | `0,0283 %` | — |

![Validação Analítica 3D — Esfera Espessa Vazada](validacao_esfera_3d.png)

**Interpretação física dos resultados:**
- O aquecimento da face interna ($\Theta_a = 100 \mspace{3mu} \mathrm{K}$) gera um perfil hiperbólico de temperatura $\theta \propto 1/r$ e fluxo de calor $q_r \propto 1/r^2$ ($10 \mspace{3mu} 000 \mspace{3mu} \mathrm{W/m}^2$ em $r=a$ decaindo para $2 \mspace{3mu} 500 \mspace{3mu} \mathrm{W/m}^2$ em $r=b$), com conservação global de energia confirmada pela integral $\int_{\Gamma} q_n \mspace{3mu} \mathrm{d}\Gamma \approx 0$;
- A expansão térmica da região interna quente é restringida pela casca externa mais fria, produzindo **compressão circunferencial máxima** na parede interna ($\sigma_{\vartheta\vartheta}(a) = -228{,}57 \mspace{3mu} \mathrm{MPa}$), **tração circunferencial** na parede externa ($\sigma_{\vartheta\vartheta}(b) = +91{,}43 \mspace{3mu} \mathrm{MPa}$) e **compressão radial** na parede ($\sigma_{rr} < 0$, anulando-se em $r = a$ e $r = b$);
- No raio intermediário $r \approx 1{,}32 \mspace{3mu} \mathrm{m}$ onde $\sigma_{rr}(r) = \sigma_{\vartheta\vartheta}(r) \approx -51{,}5 \mspace{3mu} \mathrm{MPa}$, o estado de tensão é puramente hidrostático e a tensão equivalente de von Mises anula-se ($\sigma_{\mathrm{vm}} \to 0$).

Além da esfera vazada, a implementação foi validada por uma bateria de testes unitários automatizados:
1. **Derivadas dos núcleos internos via diferenças finitas de 4ª ordem**: concordância de $1{,}6\times 10^{-16}$ em $\mathbf{u}$, $0{,}0$ em $\theta$, $4{,}9\times 10^{-12}$ em $\mathbf{q}$ e $3{,}8\times 10^{-12}$ em $\boldsymbol{\sigma}$;
2. **Teste de remendo (*patch test*) no cubo confinado 3D (`sup1..sup6`) sob gradiente térmico linear** ($\theta = g y$, solução quadrática exata $u_y = \frac{1}{2}\beta_t g y^2$): erros $< 2{,}4\times 10^{-7}$ em `quad9` (6 elementos) e $< 2{,}1\times 10^{-4}$ em `tri6` (12 elementos);
3. **Caso limite desacoplado ($\alpha_t = 0$, elastostática pura 3D sob tração uniaxial)**: reprodução exata do módulo edométrico $M$ e tensões de confinamento com erro $< 7\times 10^{-7}$;
4. **Tração pura 3D sem apoios (6 modos de corpo rígido livres)**: expansão térmica livre de um cubo sem vínculos resolvida via multiplicadores de Lagrange com erro $< 2{,}5\times 10^{-7}$ em deslocamentos e $< 7\times 10^{-8}$ em tensões nulas.

---

## 8. Uso Interativo via Jupyter Notebook (`RunCodes.ipynb`)

O caderno `RunCodes.ipynb` executa todo o fluxo didático de forma reproduzível e comentada:
1. Geração e exibição do fluxograma (`diagrama_graphviz.png`);
2. Leitura dos parâmetros (`input_data.py`) e geração da malha 3D no Gmsh (`gen_mesh.py`);
3. Pré-processamento, checagem das normais externas e renderização 3D (`preproc.py`);
4. Compilação via `Makefile` e execução do solver Fortran `thermostatic3d` (com verificação de equilíbrio global);
5. Pós-processamento gráfico (`posproc.py`) e tabela numérica ponto a ponto comparando o MEC 3D com a solução analítica exata.

---

## 9. Referências Bibliográficas

- **Rizzo, F. J.; Shippy, D. J. (1977).** *An advanced boundary integral equation method for three-dimensional thermoelasticity*. International Journal for Numerical Methods in Engineering, 11(11), 1753–1768.
- **Brebbia, C. A.; Telles, J. C. F.; Wrobel, L. C. (1984).** *Boundary Element Techniques: Theory and Applications in Engineering*. Springer-Verlag, Berlin.
- **Aliabadi, M. H. (2002).** *The Boundary Element Method, Vol. 2: Applications in Solids and Structures*. John Wiley & Sons, Cap. 4 (Thermoelasticity).
- **Gao, X.-W.; Davies, T. G. (2002).** *Boundary Element Programming in Mechanics*. Cambridge University Press.
- **Dominguez, J. (1993).** *Boundary Elements in Dynamics*. Computational Mechanics Publications / Elsevier.
- **Timoshenko, S. P.; Goodier, J. N. (1970).** *Theory of Elasticity*, 3rd ed. McGraw-Hill, Cap. 14 (Thermal Stresses).
