! ==============================================================================
! PROGRAMA: THERMOSTATIC3D (Fortran Moderno 2008 + OpenMP + LAPACK)
!
! PROPOSITO DIDATICO:
!   Solucao de problemas estacionarios tridimensionais de Termoelastoestatica
!   Linear Isotropica pelo Metodo dos Elementos de Contorno (MEC / BEM),
!   utilizando elementos isoparametricos quadraticos de superficie:
!     - Quadrilateros Lagrangeanos biquadraticos de 9 nos (quad9)
!     - Triangulos quadraticos de 6 nos (tri6)
!   formulados puramente em variaveis reais de precisao dupla (real64) e LIVRES
!   DE INTEGRAIS DE DOMINIO pela transformacao exata de Rizzo & Shippy (1977).
!
! REFERENCIAS TEORICAS CLASSICAS:
!   - Rizzo, F. J.; Shippy, D. J. (1977). "An advanced boundary integral
!     equation method for three-dimensional thermoelasticity", Int. J. Numer.
!     Methods Eng., 11(11), 1753-1768.
!   - Brebbia, C. A.; Telles, J. C. F.; Wrobel, L. C. (1984). "Boundary Element
!     Techniques: Theory and Applications in Engineering", Springer-Verlag.
!   - Aliabadi, M. H. (2002). "The Boundary Element Method, Vol. 2: Applications
!     in Solids and Structures", Wiley, Cap. 4 (Thermoelasticity).
!   - Gao, X.-W.; Davies, T. G. (2002). "Boundary Element Programming in
!     Mechanics", Cambridge University Press (Traction-Recovery 3D).
!   - Timoshenko, S. P.; Goodier, J. N. (1970). "Theory of Elasticity", 3rd ed.,
!     McGraw-Hill, Cap. 14 (Thermal Stresses).
!
! EQUACOES GOVERNANTES 3D (sem forcas de corpo nem geracao interna de calor):
!   1) Conducao estacionaria de Fourier / Laplace:
!        k_t * nabla^2(theta) = 0,       q_i = -k_t * theta_{,i}
!   2) Equilibrio termoelastico de Navier-Duhamel-Neumann (i, j = 1, 2, 3):
!        G * u_{i,jj} + (lambda + G) * u_{j,ji} - gamma_t * theta_{,i} = 0
!        sigma_{ij} = lambda * u_{k,k} * delta_{ij}
!                   + G * (u_{i,j} + u_{j,i}) - gamma_t * theta * delta_{ij}
!   com:
!        E       = 2 * G * (1 + nu)
!        lambda  = 2 * G * nu / (1 - 2 * nu)
!        gamma_t = 2 * G * (1 + nu) / (1 - 2 * nu) * alpha_t = (3*lambda + 2*G)*alpha_t
!        beta_t  = (1 + nu) * alpha_t / (1 - nu) = gamma_t / (lambda + 2 * G)
!
! FORMULACAO DO MEC 3D ACOPLADO (4 graus de liberdade reais por no):
!   - Variaveis primarias nodais continuas : u = [ u_x, u_y, u_z, theta ]^T
!   - Variaveis secundarias por no local   : t = [ t_x, t_y, t_z, q_n   ]^T
!       onde t_i = sigma_{ij} * n_j (tracoes termoelasticas totais, incluindo
!       a parcela termica -gamma_t * theta * n_i) e q_n = -k_t * d(theta)/dn.
!   - Equacao Integral de Contorno acoplada livre de integrais de dominio:
!       c(xi) * u(xi) + int_Gamma T*(xi, x) * u(x) dGamma
!                     = int_Gamma U*(xi, x) * t(x) dGamma
!     discretizada em [H]{u} = [G]{t} ===> [A]{x} = {b} (4*N x 4*N).
!
! ARQUITETURA MODULAR (Fortran 2008 + OpenMP + LAPACK):
!   1. bem_constants       : precisao real64, constantes e quadraturas de Gauss
!   2. bem_types           : tipos bem_model_t e elem_gauss_data_t
!   3. bem_geometry        : funcoes de forma quad9/tri6, normais e pre-calculo
!   4. bem_kernels         : nucleos Kelvin + Laplace + Rizzo-Shippy 3D e
!                            integracao regular/quase-singular e polar singular
!   5. bem_assembly        : montagem OpenMP de [H]/[G] e aplicacao de CCs
!   6. bem_solver          : equilibracao bilateral, modos de corpo rigido 3D
!                            e resolucao via LAPACK DGESV
!   7. bem_stress          : tensoes no contorno (Traction-Recovery 3D com
!                            termo termico), tensoes principais/von Mises e
!                            identidades integrais 3D nos pontos internos
!   8. bem_io_and_postproc : leitura da entrada, recuperacao de campos e saidas
! ==============================================================================

module bem_constants
    use, intrinsic :: iso_fortran_env, only: dp => real64, &
                                             stdout => output_unit, &
                                             stderr => error_unit
    implicit none
    public

    ! Constantes matematicas fundamentais em precisao dupla (64 bits)
    real(dp), parameter :: PI         = 4.0_dp * atan(1.0_dp)
    real(dp), parameter :: FOUR_PI    = 4.0_dp * PI
    real(dp), parameter :: EIGHT_PI   = 8.0_dp * PI
    real(dp), parameter :: SIXTEEN_PI = 16.0_dp * PI

    ! Dimensoes basicas dos elementos isoparametricos quadraticos 3D
    integer, parameter :: NDOF_NODE      = 4   ! (u_x, u_y, u_z, theta) / (t_x, t_y, t_z, q_n)
    integer, parameter :: MAX_ELEM_NODES = 9   ! 9 para quad9, 6 para tri6
    integer, parameter :: MAX_GAUSS_PTS  = 36  ! 6x6 = 36 para quad9 (4x4 = 16 para tri6)

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 6 pontos em [-1, 1] (precisao dupla).
    ! Utilizada na integracao regular de elementos quad9 (6x6 = 36 pontos).
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_QUAD_PTS(6) = [ &
         0.23861918608319693_dp, -0.23861918608319693_dp, &
         0.66120938646626459_dp, -0.66120938646626459_dp, &
         0.93246951420315205_dp, -0.93246951420315205_dp  ]

    real(dp), parameter :: GAUSS_QUAD_WTS(6) = [ &
         0.46791393457269126_dp,  0.46791393457269126_dp, &
         0.36076157304813861_dp,  0.36076157304813861_dp, &
         0.17132449237917050_dp,  0.17132449237917050_dp  ]

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss 4x4 = 16 pontos para triangulos regulares (tri6):
    !   - GAUSS_TRI_RR / GAUSS_TRI_WTS_I : Gauss-Legendre em [0, 1]
    !   - GAUSS_TRI_SS / GAUSS_TRI_WTS_J : Gauss-Jacobi (peso 1-s) em [0, 1]
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_TRI_RR(4) = [ &
        0.06943184420297371_dp, 0.33000947820757187_dp, &
        0.66999052179242813_dp, 0.93056815579702629_dp ]

    real(dp), parameter :: GAUSS_TRI_SS(4) = [ &
        0.05710419611451761_dp, 0.27684301363812386_dp, &
        0.58359043236891683_dp, 0.86024013565621948_dp ]

    real(dp), parameter :: GAUSS_TRI_WTS_I(4) = [ &
        0.17392742256872693_dp, 0.32607257743127307_dp, &
        0.32607257743127307_dp, 0.17392742256872693_dp ]

    real(dp), parameter :: GAUSS_TRI_WTS_J(4) = [ &
        0.13550691343148810_dp, 0.20346456801027130_dp, &
        0.12984754760823253_dp, 0.03118097095000810_dp ]

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 8 pontos em [-1, 1] para integracao
    ! polar de Lachat-Watson (8x8 por subtriangulo -> alta exatidao em superficies
    ! quadraticas curvas) e 12 pontos para elementos vizinhos quase-singulares.
    ! --------------------------------------------------------------------------
    integer, parameter :: N_POLAR_GL = 8
    real(dp), parameter :: GAUSS_POLAR_PTS(8) = [ &
        -0.96028985649753629_dp, -0.79666647741362684_dp, &
        -0.52553240991632899_dp, -0.18343464249564978_dp, &
         0.18343464249564978_dp,  0.52553240991632899_dp, &
         0.79666647741362684_dp,  0.96028985649753629_dp ]

    real(dp), parameter :: GAUSS_POLAR_WTS(8) = [ &
         0.10122853629037618_dp,  0.22238103445337445_dp, &
         0.31370664587788738_dp,  0.36268378337836199_dp, &
         0.36268378337836199_dp,  0.31370664587788738_dp, &
         0.22238103445337445_dp,  0.10122853629037618_dp ]

    integer, parameter :: N_NEAR_GL = 12
    real(dp), parameter :: GAUSS_NEAR_PTS(12) = [ &
        -0.98156063424671924_dp, -0.90411725637047480_dp, &
        -0.76990267419430469_dp, -0.58731795428661748_dp, &
        -0.36783149899818018_dp, -0.12523340851146894_dp, &
         0.12523340851146894_dp,  0.36783149899818018_dp, &
         0.58731795428661748_dp,  0.76990267419430469_dp, &
         0.90411725637047480_dp,  0.98156063424671924_dp ]

    real(dp), parameter :: GAUSS_NEAR_WTS(12) = [ &
         0.04717533638651183_dp,  0.10693932599531818_dp, &
         0.16007832854334633_dp,  0.20316742672306584_dp, &
         0.23349253653835478_dp,  0.24914704581340288_dp, &
         0.24914704581340288_dp,  0.23349253653835478_dp, &
         0.20316742672306584_dp,  0.16007832854334633_dp, &
         0.10693932599531818_dp,  0.04717533638651183_dp ]

end module bem_constants


! ==============================================================================
! MODULO: bem_types
!   Estruturas de dados do modelo termoelastoestatico 3D (malha, propriedades,
!   condicoes de contorno por elemento/no local, adjacencia dinamica e dados
!   geometricos pre-calculados nos pontos de Gauss).
! ==============================================================================
module bem_types
    use bem_constants, only: dp, stderr, NDOF_NODE, MAX_ELEM_NODES, MAX_GAUSS_PTS, &
                             EIGHT_PI, SIXTEEN_PI
    implicit none
    public

    type :: bem_model_t
        character(len=120) :: title      = ""
        integer            :: n_nodes    = 0   ! Numero de nos de contorno (N)
        integer            :: n_elem     = 0   ! Numero de elementos de contorno (NE)
        integer            :: n_internal = 0   ! Numero de pontos internos (L)

        ! Propriedades fisicas isotropicas 3D do material
        real(dp) :: young   = 0.0_dp   ! Modulo de Young (E)
        real(dp) :: rge     = 0.0_dp   ! Modulo de cisalhamento (G ou mu)
        real(dp) :: xnu     = 0.0_dp   ! Coeficiente de Poisson (nu)
        real(dp) :: kt      = 0.0_dp   ! Condutividade termica (k_t)
        real(dp) :: alpha_t = 0.0_dp   ! Coef. de dilatacao termica linear (alpha_t)

        ! Constantes termoelasticas e de Kelvin derivadas em init_material_constants
        real(dp) :: xlame   = 0.0_dp   ! 1a constante de Lame: 2*G*nu/(1 - 2*nu)
        real(dp) :: gamma_t = 0.0_dp   ! Modulo termoelastico: (3*lambda + 2*G)*alpha_t
        real(dp) :: beta_t  = 0.0_dp   ! Fator Rizzo-Shippy 3D: (1 + nu)*alpha_t/(1 - nu)
        real(dp) :: c3      = 0.0_dp   ! 1 / (16 * pi * (1 - nu) * G)
        real(dp) :: c4      = 0.0_dp   ! 3 - 4 * nu
        real(dp) :: c5      = 0.0_dp   ! -1 / (8 * pi * (1 - nu))
        real(dp) :: c6      = 0.0_dp   ! 1 - 2 * nu

        ! Coordenadas cartesianas (x, y, z) dos nos de contorno: shape (3, n_nodes)
        real(dp), allocatable :: node_coords(:,:)

        ! Conectividade da malha de contorno:
        ! elem_num_nodes(ie) = 6 (tri6) ou 9 (quad9)
        ! elem_conn(k, ie)   = indice global (1..n_nodes) do k-esimo no local
        integer, allocatable :: elem_num_nodes(:)
        integer, allocatable :: elem_conn(:,:)

        ! Condicoes de contorno por elemento e no local:
        !   dof = 1, 2, 3 (x, y, z): 0 = deslocamento u_d prescrito, 1 = tracao total t_d
        !   dof = 4 (termico)      : 0 = temperatura theta prescrita, 1 = fluxo normal q_n
        ! bc_type(4, n_elem), bc_val(4, MAX_ELEM_NODES, n_elem)
        integer,  allocatable :: bc_type(:,:)
        real(dp), allocatable :: bc_val(:,:,:)

        ! Coordenadas cartesianas dos pontos internos no dominio: shape (3, n_internal)
        real(dp), allocatable :: internal_coords(:,:)

        ! Tabela dinamica de adjacencia no -> elementos (sem limite estatico arbitrario)
        integer, allocatable :: node_elem_count(:)
        integer, allocatable :: node_elements(:,:)
    end type bem_model_t

    ! Grandezas geometricas pre-calculadas nos pontos de Gauss regulares de cada elemento
    type :: elem_gauss_data_t
        integer  :: n_gp = 0
        real(dp) :: xg(3, MAX_GAUSS_PTS)                    = 0.0_dp
        real(dp) :: normal(3, MAX_GAUSS_PTS)                = 0.0_dp
        real(dp) :: weight_jac(MAX_GAUSS_PTS)               = 0.0_dp
        real(dp) :: shape_fn(MAX_ELEM_NODES, MAX_GAUSS_PTS) = 0.0_dp
        ! Dados auxiliares do elemento para deteccao de quase-singularidade
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES)             = 0.0_dp
        real(dp) :: centroid(3)                             = 0.0_dp
        real(dp) :: radius_sq                               = 0.0_dp
    end type elem_gauss_data_t

contains

    ! --------------------------------------------------------------------------
    ! Valida as propriedades termoelasticas isotropicas 3D e inicializa todas as
    ! constantes constitutivas e de Kelvin / Rizzo-Shippy.
    ! --------------------------------------------------------------------------
    subroutine init_material_constants(model)
        type(bem_model_t), intent(inout) :: model

        if (model%xnu <= -1.0_dp .or. model%xnu >= 0.5_dp) then
            write(stderr, '(A, ES14.6)') &
                "ERRO: Coeficiente de Poisson invalido para 3D (-1 < nu < 0.5): ", model%xnu
            error stop 1
        end if

        if (model%rge <= 0.0_dp .and. model%young > 0.0_dp) then
            model%rge = model%young / (2.0_dp * (1.0_dp + model%xnu))
        else if (model%rge > 0.0_dp) then
            model%young = 2.0_dp * model%rge * (1.0_dp + model%xnu)
        else
            write(stderr, '(A)') &
                "ERRO: Modulo de cisalhamento (rge) ou modulo de Young (young) deve ser positivo."
            error stop 1
        end if

        if (model%kt <= 0.0_dp) then
            write(stderr, '(A, ES14.6)') &
                "ERRO: Condutividade termica (kt) deve ser estritamente positiva: ", model%kt
            error stop 1
        end if

        ! Constantes constitutivas termoelasticas 3D
        model%xlame   = 2.0_dp * model%rge * model%xnu / (1.0_dp - 2.0_dp * model%xnu)
        model%gamma_t = (3.0_dp * model%xlame + 2.0_dp * model%rge) * model%alpha_t
        model%beta_t  = (1.0_dp + model%xnu) * model%alpha_t / (1.0_dp - model%xnu)

        ! Constantes da solucao fundamental de Kelvin 3D
        model%c3 =  1.0_dp / (SIXTEEN_PI * (1.0_dp - model%xnu) * model%rge)
        model%c4 =  3.0_dp - 4.0_dp * model%xnu
        model%c5 = -1.0_dp / (EIGHT_PI * (1.0_dp - model%xnu))
        model%c6 =  1.0_dp - 2.0_dp * model%xnu
    end subroutine init_material_constants


    ! --------------------------------------------------------------------------
    ! Libera de forma limpa toda a memoria dinamica alocada na estrutura.
    ! --------------------------------------------------------------------------
    subroutine free_bem_model(model)
        type(bem_model_t), intent(inout) :: model

        if (allocated(model%node_coords))     deallocate(model%node_coords)
        if (allocated(model%elem_num_nodes))  deallocate(model%elem_num_nodes)
        if (allocated(model%elem_conn))       deallocate(model%elem_conn)
        if (allocated(model%bc_type))         deallocate(model%bc_type)
        if (allocated(model%bc_val))          deallocate(model%bc_val)
        if (allocated(model%internal_coords)) deallocate(model%internal_coords)
        if (allocated(model%node_elem_count)) deallocate(model%node_elem_count)
        if (allocated(model%node_elements))   deallocate(model%node_elements)
    end subroutine free_bem_model

end module bem_types


! ==============================================================================
! MODULO: bem_geometry
!   Funcoes de forma isoparametricas quadraticas (quad9 e tri6), vetores
!   tangentes, normal unitaria externa, Jacobiano superficial e pre-calculo
!   paralelo com OpenMP dos pontos de Gauss regulares.
! ==============================================================================
module bem_geometry
    use bem_constants, only: dp, MAX_ELEM_NODES, &
                             GAUSS_QUAD_PTS, GAUSS_QUAD_WTS, &
                             GAUSS_TRI_RR, GAUSS_TRI_SS, &
                             GAUSS_TRI_WTS_I, GAUSS_TRI_WTS_J
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Avalia as funcoes de forma N_k(xi1, xi2) e suas derivadas parciais em
    ! relacao as coordenadas intrinsecas (xi1, xi2):
    !   - ncone = 9: Quadrilatero Lagrangeano biquadratico em [-1, 1]^2
    !                (1,3,5,7 vertices; 2,4,6,8 meios das arestas; 9 centro)
    !   - ncone = 6: Triangulo quadratico em coordenadas de area (xi1, xi2, xi3)
    !                (1,2,3 vertices; 4,5,6 meios das arestas 1-2, 2-3, 3-1)
    ! --------------------------------------------------------------------------
    pure subroutine eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: xi1, xi2
        real(dp), intent(out) :: N_val(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi2(MAX_ELEM_NODES)

        real(dp) :: xi3

        N_val   = 0.0_dp
        dN_dxi1 = 0.0_dp
        dN_dxi2 = 0.0_dp

        if (ncone == 9) then
            N_val(1) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 - 1.0_dp)
            N_val(2) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 - 1.0_dp)
            N_val(3) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 - 1.0_dp)
            N_val(4) = 0.50_dp * xi1 * (xi1 + 1.0_dp) * (1.0_dp - xi2**2)
            N_val(5) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 + 1.0_dp)
            N_val(6) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 + 1.0_dp)
            N_val(7) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 + 1.0_dp)
            N_val(8) = 0.50_dp * xi1 * (xi1 - 1.0_dp) * (1.0_dp - xi2**2)
            N_val(9) = (1.0_dp - xi1**2) * (1.0_dp - xi2**2)

            dN_dxi1(1) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(2) = -xi1 * xi2 * (xi2 - 1.0_dp)
            dN_dxi1(3) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(4) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(5) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(6) = -xi1 * xi2 * (xi2 + 1.0_dp)
            dN_dxi1(7) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(8) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(9) = -2.0_dp * xi1 * (1.0_dp - xi2**2)

            dN_dxi2(1) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(2) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(3) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(4) = -xi1 * xi2 * (xi1 + 1.0_dp)
            dN_dxi2(5) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(6) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(7) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(8) = -xi1 * xi2 * (xi1 - 1.0_dp)
            dN_dxi2(9) = -2.0_dp * xi2 * (1.0_dp - xi1**2)
        else
            xi3 = 1.0_dp - xi1 - xi2
            N_val(1) = xi1 * (2.0_dp * xi1 - 1.0_dp)
            N_val(2) = xi2 * (2.0_dp * xi2 - 1.0_dp)
            N_val(3) = xi3 * (2.0_dp * xi3 - 1.0_dp)
            N_val(4) = 4.0_dp * xi1 * xi2
            N_val(5) = 4.0_dp * xi2 * xi3
            N_val(6) = 4.0_dp * xi3 * xi1

            dN_dxi1(1) =  4.0_dp * xi1 - 1.0_dp
            dN_dxi1(2) =  0.0_dp
            dN_dxi1(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi1(4) =  4.0_dp * xi2
            dN_dxi1(5) = -4.0_dp * xi2
            dN_dxi1(6) =  4.0_dp * (xi3 - xi1)

            dN_dxi2(1) =  0.0_dp
            dN_dxi2(2) =  4.0_dp * xi2 - 1.0_dp
            dN_dxi2(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi2(4) =  4.0_dp * xi1
            dN_dxi2(5) =  4.0_dp * (xi3 - xi2)
            dN_dxi2(6) = -4.0_dp * xi1
        end if
    end subroutine eval_shape_functions


    ! --------------------------------------------------------------------------
    ! Calcula o ponto cartesiano x(xi1, xi2), o Jacobiano superficial J e o
    ! vetor normal unitario externo n = (t1 x t2) / ||t1 x t2||.
    ! --------------------------------------------------------------------------
    pure subroutine surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                             x_gp, normal, jacobian)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(in)  :: N_val(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi2(MAX_ELEM_NODES)
        real(dp), intent(out) :: x_gp(3)
        real(dp), intent(out) :: normal(3)
        real(dp), intent(out) :: jacobian

        real(dp) :: t1(3), t2(3), cross_vec(3)
        integer  :: d

        do d = 1, 3
            x_gp(d) = sum(N_val(1:ncone)   * elem_xyz(d, 1:ncone))
            t1(d)   = sum(dN_dxi1(1:ncone) * elem_xyz(d, 1:ncone))
            t2(d)   = sum(dN_dxi2(1:ncone) * elem_xyz(d, 1:ncone))
        end do

        cross_vec(1) = t1(2) * t2(3) - t1(3) * t2(2)
        cross_vec(2) = t1(3) * t2(1) - t1(1) * t2(3)
        cross_vec(3) = t1(1) * t2(2) - t1(2) * t2(1)

        jacobian = norm2(cross_vec)
        normal   = cross_vec / jacobian
    end subroutine surface_point_and_normal


    ! --------------------------------------------------------------------------
    ! Pre-calcula em paralelo (OpenMP) coordenadas, normais, funcoes de forma,
    ! pesos*Jacobiano, centroide e raio caracteristico de todos os elementos.
    ! --------------------------------------------------------------------------
    subroutine precompute_elements_gauss(model, elem_gauss)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(out) :: elem_gauss(:)

        integer  :: ie, m, global_node, ncone, npg, i, j, gp
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES), centroid(3), dvec(3)
        real(dp) :: xi1, xi2, jacobian, w_ij, r2_max
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)

        !$omp parallel do default(none) &
        !$omp shared(model, elem_gauss) &
        !$omp private(ie, m, global_node, ncone, npg, i, j, gp, elem_xyz, &
        !$omp         centroid, dvec, xi1, xi2, jacobian, w_ij, r2_max, &
        !$omp         N_val, dN_dxi1, dN_dxi2) &
        !$omp schedule(static)
        do ie = 1, model%n_elem
            ncone    = model%elem_num_nodes(ie)
            elem_xyz = 0.0_dp
            centroid = 0.0_dp

            do m = 1, ncone
                global_node    = model%elem_conn(m, ie)
                elem_xyz(:, m) = model%node_coords(:, global_node)
                centroid       = centroid + elem_xyz(:, m)
            end do
            centroid = centroid / real(ncone, dp)

            r2_max = 0.0_dp
            do m = 1, ncone
                dvec   = elem_xyz(:, m) - centroid
                r2_max = max(r2_max, dot_product(dvec, dvec))
            end do

            elem_gauss(ie)%elem_xyz  = elem_xyz
            elem_gauss(ie)%centroid  = centroid
            elem_gauss(ie)%radius_sq = r2_max

            if (ncone == 9) then
                npg = 6
            else
                npg = 4
            end if
            elem_gauss(ie)%n_gp = npg * npg

            do i = 1, npg
                do j = 1, npg
                    gp = npg * (i - 1) + j

                    if (ncone == 9) then
                        xi1  = GAUSS_QUAD_PTS(i)
                        xi2  = GAUSS_QUAD_PTS(j)
                        w_ij = GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)
                    else
                        xi1  = GAUSS_TRI_SS(j)
                        xi2  = GAUSS_TRI_RR(i) * (1.0_dp - GAUSS_TRI_SS(j))
                        w_ij = GAUSS_TRI_WTS_I(i) * GAUSS_TRI_WTS_J(j)
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  elem_gauss(ie)%xg(:, gp), &
                                                  elem_gauss(ie)%normal(:, gp), &
                                                  jacobian)

                    elem_gauss(ie)%shape_fn(:, gp) = N_val
                    elem_gauss(ie)%weight_jac(gp)  = jacobian * w_ij
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine precompute_elements_gauss

end module bem_geometry


! ==============================================================================
! MODULO: bem_kernels
!   Solucoes fundamentais estacionarias 3D acopladas:
!     - Laplace 3D (conducao termica consistente com q_n = -k_t * d(theta)/dn)
!     - Kelvin 3D (elastoestatica isotropica: U*_ij, T*_ij)
!     - Rizzo & Shippy 3D (acoplamento termoelastico de contorno: P*_i, Q*_i)
!   Integracao regular, quase-singular (12x12 automatico para elementos
!   vizinhos) e singular polar de Lachat-Watson (8x8 por subtriangulo).
! ==============================================================================
module bem_kernels
    use bem_constants, only: dp, FOUR_PI, EIGHT_PI, NDOF_NODE, MAX_ELEM_NODES, &
                             N_POLAR_GL, GAUSS_POLAR_PTS, GAUSS_POLAR_WTS, &
                             N_NEAR_GL, GAUSS_NEAR_PTS, GAUSS_NEAR_WTS
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_geometry,  only: eval_shape_functions, surface_point_and_normal
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Solucao fundamental estacionaria 3D de Laplace consistente com o fluxo
    ! termico normal externo q_n = -k_t * d(theta)/dn:
    !   c(xi)*theta(xi) + int_Gamma T*_44 * theta dGamma = int_Gamma U*_44 * q_n dGamma
    ! onde:
    !   U*_44(xi, x) = -1 / (4 * pi * k_t * r)
    !   T*_44(xi, x) = -(dr/dn) / (4 * pi * r^2)
    ! --------------------------------------------------------------------------
    pure subroutine fundamental_solution_laplace_3d(xi, xg, normal, kt, u_star, t_star)
        real(dp), intent(in)  :: xi(3)
        real(dp), intent(in)  :: xg(3)
        real(dp), intent(in)  :: normal(3)
        real(dp), intent(in)  :: kt
        real(dp), intent(out) :: u_star
        real(dp), intent(out) :: t_star

        real(dp) :: r_vec(3), r, dr_dn

        r_vec = xg - xi
        r     = norm2(r_vec)
        dr_dn = dot_product(r_vec, normal) / r

        u_star = -1.0_dp / (FOUR_PI * kt * r)
        t_star = -dr_dn  / (FOUR_PI * r * r)
    end subroutine fundamental_solution_laplace_3d


    ! --------------------------------------------------------------------------
    ! Solucao fundamental estacionaria 3D acoplada (4x4 real) da
    ! Termoelastoestatica Linear sem integrais de dominio:
    !
    !   [ U*_11  U*_12  U*_13  P*_1  ]       [ T*_11  T*_12  T*_13  Q*_1  ]
    !   [ U*_21  U*_22  U*_23  P*_2  ]       [ T*_21  T*_22  T*_23  Q*_2  ]
    !   [ U*_31  U*_32  U*_33  P*_3  ]       [ T*_31  T*_32  T*_33  Q*_3  ]
    !   [   0      0      0    U*_44 ]       [   0      0      0    T*_44 ]
    !
    ! Nucleos de Rizzo & Shippy (1977) em 3D (beta_t = (1 + nu)*alpha_t/(1 - nu)):
    !   P*_i = U*_i4 = +beta_t / (8 * pi * k_t) * r_{,i}               [O(1)]
    !   Q*_i = T*_i4 = -beta_t / (8 * pi * r) * (n_i - r_{,i} * dr/dn) [O(1/r)]
    ! --------------------------------------------------------------------------
    pure subroutine fundamental_solution_thermoelastic_3d(xi, xg, normal, model, u_star, t_star)
        real(dp),          intent(in)  :: xi(3)
        real(dp),          intent(in)  :: xg(3)
        real(dp),          intent(in)  :: normal(3)
        type(bem_model_t), intent(in)  :: model
        real(dp),          intent(out) :: u_star(NDOF_NODE, NDOF_NODE)
        real(dp),          intent(out) :: t_star(NDOF_NODE, NDOF_NODE)

        real(dp) :: r_vec(3), rd(3), r, inv_r, inv_r2, dr_dn
        real(dp) :: c3_r, c5_r2, p_fac, q_fac, delta_ij
        integer  :: i, j

        r_vec  = xg - xi
        r      = norm2(r_vec)
        inv_r  = 1.0_dp / r
        inv_r2 = inv_r * inv_r
        rd     = r_vec * inv_r
        dr_dn  = dot_product(rd, normal)

        u_star = 0.0_dp
        t_star = 0.0_dp

        ! 1. Bloco mecanico 3x3 (Solucao fundamental de Kelvin 3D)
        c3_r  = model%c3 * inv_r
        c5_r2 = model%c5 * inv_r2

        do j = 1, 3
            do i = 1, 3
                delta_ij = merge(1.0_dp, 0.0_dp, i == j)
                u_star(i, j) = (model%c4 * delta_ij + rd(i) * rd(j)) * c3_r
                t_star(i, j) = c5_r2 * (dr_dn * (model%c6 * delta_ij + 3.0_dp * rd(i) * rd(j)) + &
                                        model%c6 * (normal(i) * rd(j) - normal(j) * rd(i)))
            end do
        end do

        ! 2. Bloco de acoplamento termoelastico 3x1 (Rizzo & Shippy 3D)
        p_fac =  model%beta_t / (EIGHT_PI * model%kt)
        q_fac = -model%beta_t * inv_r / EIGHT_PI
        do i = 1, 3
            u_star(i, 4) = p_fac * rd(i)
            t_star(i, 4) = q_fac * (normal(i) - rd(i) * dr_dn)
        end do

        ! 3. Bloco termico 1x1 (Solucao fundamental de Laplace 3D com q_n = -k_t dtheta/dn)
        u_star(4, 4) = -inv_r  / (FOUR_PI * model%kt)
        t_star(4, 4) = -dr_dn * inv_r2 / FOUR_PI
    end subroutine fundamental_solution_thermoelastic_3d


    ! --------------------------------------------------------------------------
    ! Integracao numerica sobre um elemento regular (xi nao pertence ao elemento).
    ! Utiliza a quadratura pre-calculada (6x6 em quad9 / 4x4 em tri6) no campo
    ! distante e comuta automaticamente para quadratura refinada 12x12 quando xi
    ! encontra-se na vizinhanca quase-singular do elemento (ex.: arestas de 90°).
    ! --------------------------------------------------------------------------
    pure subroutine integrate_regular_element(xi, ncone, eg, model, hw, gw)
        real(dp),                intent(in)  :: xi(3)
        integer,                 intent(in)  :: ncone
        type(elem_gauss_data_t), intent(in)  :: eg
        type(bem_model_t),       intent(in)  :: model
        real(dp),                intent(out) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),                intent(out) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)

        integer  :: gp, k, i, j
        real(dp) :: dvec(3), dist2, n_wjac
        real(dp) :: xi1, xi2, tri_jac, jacobian, w_gp
        real(dp) :: x_gp(3), normal(3)
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)
        real(dp) :: u_star(NDOF_NODE, NDOF_NODE), t_star(NDOF_NODE, NDOF_NODE)

        hw = 0.0_dp
        gw = 0.0_dp

        dvec  = xi - eg%centroid
        dist2 = dot_product(dvec, dvec)

        if (dist2 > 9.0_dp * eg%radius_sq) then
            ! Caminho rapido: quadratura padrao pre-calculada (6x6 quad9 / 4x4 tri6)
            do gp = 1, eg%n_gp
                call fundamental_solution_thermoelastic_3d(xi, eg%xg(:, gp), eg%normal(:, gp), &
                                                           model, u_star, t_star)
                do k = 1, ncone
                    n_wjac       = eg%shape_fn(k, gp) * eg%weight_jac(gp)
                    gw(:, :, k)  = gw(:, :, k) + u_star * n_wjac
                    hw(:, :, k)  = hw(:, :, k) + t_star * n_wjac
                end do
            end do
        else
            ! Caminho quase-singular: quadratura refinada 12x12 (Gauss-Legendre / Duffy)
            do i = 1, N_NEAR_GL
                do j = 1, N_NEAR_GL
                    if (ncone == 9) then
                        xi1     = GAUSS_NEAR_PTS(i)
                        xi2     = GAUSS_NEAR_PTS(j)
                        tri_jac = 1.0_dp
                    else
                        xi1     = 0.5_dp  * (1.0_dp + GAUSS_NEAR_PTS(i))
                        xi2     = 0.25_dp * (1.0_dp - GAUSS_NEAR_PTS(i)) * (1.0_dp + GAUSS_NEAR_PTS(j))
                        tri_jac = 0.125_dp * (1.0_dp - GAUSS_NEAR_PTS(i))
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, eg%elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  x_gp, normal, jacobian)
                    call fundamental_solution_thermoelastic_3d(xi, x_gp, normal, model, u_star, t_star)

                    w_gp = GAUSS_NEAR_WTS(i) * GAUSS_NEAR_WTS(j) * tri_jac * jacobian
                    do k = 1, ncone
                        n_wjac      = N_val(k) * w_gp
                        gw(:, :, k) = gw(:, :, k) + u_star * n_wjac
                        hw(:, :, k) = hw(:, :, k) + t_star * n_wjac
                    end do
                end do
            end do
        end if
    end subroutine integrate_regular_element


    ! --------------------------------------------------------------------------
    ! Integracao polar de Lachat-Watson sobre um subtriangulo no espaco natural
    ! (xi1, xi2) com primeiro vertice V^(1) = (v1(1), v2(1)) no no singular.
    !
    ! REGULARIZACAO SINGULAR 3D:
    !   - O Jacobiano polar 0.25*(t1 + 1)*Area_xi = O(r) cancela exatamente:
    !       * U*_ij  = O(1/r)  (Kelvin)         -> integrado p/ todo k
    !       * U*_44  = O(1/r)  (Laplace)        -> integrado p/ todo k
    !       * P*_i   = O(1)    (Rizzo-Shippy)   -> integrado p/ todo k
    !       * Q*_i   = O(1/r)  (Rizzo-Shippy)   -> integrado p/ todo k (inclusive k=local_node!)
    !   - Para os nucleos fortemente singulares T*_ij = O(1/r^2) e T*_44 = O(1/r^2):
    !       * Para k /= local_node, N_k = O(r) regulariza completamente o integrando;
    !       * Para k == local_node, os blocos diagonais H_ii sao obtidos pela
    !         condicao de translacao de corpo rigido e temperatura constante.
    ! --------------------------------------------------------------------------
    pure subroutine integrate_polar_subtriangle(xi, local_node, ncone, elem_xyz, model, &
                                                area_xi, v1, v2, hw, gw)
        real(dp),          intent(in)    :: xi(3)
        integer,           intent(in)    :: local_node
        integer,           intent(in)    :: ncone
        real(dp),          intent(in)    :: elem_xyz(3, MAX_ELEM_NODES)
        type(bem_model_t), intent(in)    :: model
        real(dp),          intent(in)    :: area_xi
        real(dp),          intent(in)    :: v1(3), v2(3)
        real(dp),          intent(inout) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),          intent(inout) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)

        integer  :: i, j, k
        real(dp) :: s1, s2, xi1, xi2, jacobian, polar_weight, weight_k
        real(dp) :: x_gp(3), normal(3)
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)
        real(dp) :: u_star(NDOF_NODE, NDOF_NODE), t_star(NDOF_NODE, NDOF_NODE)

        do i = 1, N_POLAR_GL
            s1 = 0.5_dp * (GAUSS_POLAR_PTS(i) + 1.0_dp)
            do j = 1, N_POLAR_GL
                s2 = 0.5_dp * (GAUSS_POLAR_PTS(j) + 1.0_dp)

                xi1 = (1.0_dp - s1) * v1(1) + s1 * (1.0_dp - s2) * v1(2) + s1 * s2 * v1(3)
                xi2 = (1.0_dp - s1) * v2(1) + s1 * (1.0_dp - s2) * v2(2) + s1 * s2 * v2(3)

                call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                              x_gp, normal, jacobian)
                call fundamental_solution_thermoelastic_3d(xi, x_gp, normal, model, u_star, t_star)

                polar_weight = jacobian * (GAUSS_POLAR_PTS(i) + 1.0_dp) * area_xi &
                             * 0.25_dp * GAUSS_POLAR_WTS(i) * GAUSS_POLAR_WTS(j)

                do k = 1, ncone
                    weight_k = N_val(k) * polar_weight

                    ! Todos os nucleos de [G] sao fracamente singulares ou limitados
                    gw(:, :, k) = gw(:, :, k) + u_star * weight_k

                    ! O acoplamento termoelastico Q*_i = T*_i4 e apenas O(1/r):
                    ! integrado diretamente inclusive para k == local_node!
                    hw(1:3, 4, k) = hw(1:3, 4, k) + t_star(1:3, 4) * weight_k

                    ! Blocos fortemente singulares T*_ij e T*_44 apenas fora da diagonal
                    if (k /= local_node) then
                        hw(1:3, 1:3, k) = hw(1:3, 1:3, k) + t_star(1:3, 1:3) * weight_k
                        hw(4, 4, k)     = hw(4, 4, k)     + t_star(4, 4)     * weight_k
                    end if
                end do
            end do
        end do
    end subroutine integrate_polar_subtriangle


    ! --------------------------------------------------------------------------
    ! Integracao singular sobre um elemento que contem o no de colocacao na
    ! posicao local 'local_node' (1..ncone), subdividindo em subtriangulos
    ! polares irradiando do no singular (Lachat-Watson).
    ! --------------------------------------------------------------------------
    pure subroutine integrate_singular_element(local_node, ncone, elem_xyz, model, hw, gw)
        integer,           intent(in)  :: local_node
        integer,           intent(in)  :: ncone
        real(dp),          intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        type(bem_model_t), intent(in)  :: model
        real(dp),          intent(out) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),          intent(out) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)

        real(dp), parameter :: QUAD_XI1(9) = [ &
            -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp, -1.0_dp, -1.0_dp,  0.0_dp ]
        real(dp), parameter :: QUAD_XI2(9) = [ &
            -1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp,  0.0_dp ]

        real(dp), parameter :: TRI_XI1(6) = [ 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp ]
        real(dp), parameter :: TRI_XI2(6) = [ 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp ]

        real(dp) :: cyc_xi1(15), cyc_xi2(15)
        real(dp) :: xi_colloc(3), v1(3), v2(3), area_xi
        integer  :: k, m

        hw = 0.0_dp
        gw = 0.0_dp

        xi_colloc = elem_xyz(:, local_node)

        if (ncone == 9) then
            cyc_xi1(1:8)  = QUAD_XI1(1:8)
            cyc_xi1(9:15) = QUAD_XI1(1:7)
            cyc_xi2(1:8)  = QUAD_XI2(1:8)
            cyc_xi2(9:15) = QUAD_XI2(1:7)

            v1(1) = QUAD_XI1(local_node)
            v2(1) = QUAD_XI2(local_node)

            select case (local_node)
            case (1, 3, 5, 7)
                area_xi = 2.0_dp
                do k = 1, 2
                    m     = 2 * k
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, model, &
                                                     area_xi, v1, v2, hw, gw)
                end do

            case (2, 4, 6, 8)
                do k = 1, 3
                    m       = 2 * k - 1
                    v1(2)   = cyc_xi1(local_node + m)
                    v2(2)   = cyc_xi2(local_node + m)
                    v1(3)   = cyc_xi1(local_node + m + 2)
                    v2(3)   = cyc_xi2(local_node + m + 2)
                    area_xi = 0.5_dp * ( v1(2)*v2(3) + v1(1)*v2(2) + v1(3)*v2(1) &
                                       - v1(2)*v2(1) - v1(3)*v2(2) - v1(1)*v2(3) )
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, model, &
                                                     area_xi, v1, v2, hw, gw)
                end do

            case (9)
                area_xi = 1.0_dp
                do k = 1, 4
                    m     = 2 * k - 1
                    v1(2) = cyc_xi1(m)
                    v2(2) = cyc_xi2(m)
                    v1(3) = cyc_xi1(m + 2)
                    v2(3) = cyc_xi2(m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, model, &
                                                     area_xi, v1, v2, hw, gw)
                end do
            end select

        else
            v1(1) = TRI_XI1(local_node)
            v2(1) = TRI_XI2(local_node)

            select case (local_node)
            case (1)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            case (2)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            case (3)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            case (4)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            case (5)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            case (6)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, model, &
                                                 area_xi, v1, v2, hw, gw)
            end select
        end if
    end subroutine integrate_singular_element

end module bem_kernels


! ==============================================================================
! MODULO: bem_assembly
!   Montagem paralela (OpenMP) das matrizes globais de influencia [H] e [G] do
!   sistema acoplado 4*N x 4*N e aplicacao das condicoes de contorno com
!   escalonamento fisico por rge (G) e kt (k_t).
! ==============================================================================
module bem_assembly
    use bem_constants, only: dp, stderr, NDOF_NODE, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_kernels,   only: integrate_regular_element, integrate_singular_element
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Monta as matrizes globais de influencia [H] e [G] para [H]{u} = [G]{t}:
    !   - H_mat(4*n_nodes, 4*n_nodes)
    !   - G_mat(4*n_nodes, 4*MAX_ELEM_NODES, n_elem)
    !
    ! Blocos diagonais H_{ii}:
    !   - Bloco mecanico 3x3 : condicao de translacao de corpo rigido 3D
    !       H_mec(i, i) = - sum_{j /= i} H_mec(i, j)
    !   - Bloco termico  1x1 : condicao de temperatura constante
    !       H_44(i, i)  = - sum_{j /= i} H_44(i, j)
    !   - Bloco termoelastico H_{1:3, 4}: integrado diretamente via Q*_i (O(1/r))
    !     sem termo livre adicional.
    ! --------------------------------------------------------------------------
    subroutine assemble_hg_matrices(model, elem_gauss, H_mat, G_mat)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(out) :: H_mat(:,:)
        real(dp),                intent(out) :: G_mat(:,:,:)

        integer  :: ndof, in_node, ie, k, m, ncone, local_node, global_node
        integer  :: row0, col0, d, j
        real(dp) :: xi(3), elem_xyz(3, MAX_ELEM_NODES)
        real(dp) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp) :: sum_mec(3, 3), sum_th
        real(dp), allocatable :: h_rows(:,:)

        ndof  = NDOF_NODE * model%n_nodes
        H_mat = 0.0_dp
        G_mat = 0.0_dp

        !$omp parallel default(none) &
        !$omp shared(model, elem_gauss, H_mat, G_mat, ndof) &
        !$omp private(in_node, ie, k, m, ncone, local_node, global_node, &
        !$omp         row0, col0, d, j, xi, elem_xyz, hw, gw, sum_mec, sum_th, h_rows)
        allocate(h_rows(NDOF_NODE, ndof))

        !$omp do schedule(dynamic)
        do in_node = 1, model%n_nodes
            xi     = model%node_coords(:, in_node)
            row0   = NDOF_NODE * (in_node - 1)
            h_rows = 0.0_dp

            do ie = 1, model%n_elem
                ncone = model%elem_num_nodes(ie)

                local_node = 0
                do k = 1, ncone
                    if (model%elem_conn(k, ie) == in_node) then
                        local_node = k
                        exit
                    end if
                end do

                if (local_node > 0) then
                    elem_xyz = elem_gauss(ie)%elem_xyz
                    call integrate_singular_element(local_node, ncone, elem_xyz, model, hw, gw)
                else
                    call integrate_regular_element(xi, ncone, elem_gauss(ie), model, hw, gw)
                end if

                ! Armazena coeficientes de influencia [G] por no local do elemento
                do k = 1, ncone
                    col0 = NDOF_NODE * (k - 1)
                    G_mat(row0 + 1 : row0 + NDOF_NODE, col0 + 1 : col0 + NDOF_NODE, ie) = gw(:, :, k)
                end do

                ! Acumula coeficientes de influencia [H] nas 4 linhas do no de colocacao
                do k = 1, ncone
                    global_node = model%elem_conn(k, ie)
                    col0        = NDOF_NODE * (global_node - 1)

                    ! Acoplamento termoelastico Q*_i (col 4) acumulado SEMPRE (inclusive i == j)
                    h_rows(1:3, col0 + 4) = h_rows(1:3, col0 + 4) + hw(1:3, 4, k)

                    ! Blocos mecanico e termico apenas para j /= in_node
                    if (global_node /= in_node) then
                        h_rows(1:3, col0 + 1 : col0 + 3) = &
                            h_rows(1:3, col0 + 1 : col0 + 3) + hw(1:3, 1:3, k)
                        h_rows(4, col0 + 4) = h_rows(4, col0 + 4) + hw(4, 4, k)
                    end if
                end do
            end do

            ! Termos diagonais H_{ii}: translacao de corpo rigido (1:3,1:3) e temperatura constante (4,4)
            sum_mec = 0.0_dp
            sum_th  = 0.0_dp
            do m = 1, model%n_nodes
                if (m /= in_node) then
                    col0    = NDOF_NODE * (m - 1)
                    sum_mec = sum_mec + h_rows(1:3, col0 + 1 : col0 + 3)
                    sum_th  = sum_th  + h_rows(4, col0 + 4)
                end if
            end do

            col0 = NDOF_NODE * (in_node - 1)
            h_rows(1:3, col0 + 1 : col0 + 3) = -sum_mec
            h_rows(4, col0 + 4)              = -sum_th

            ! Copia unica das 4 linhas privadas para a matriz global H_mat
            do d = 1, NDOF_NODE
                do j = 1, ndof
                    H_mat(row0 + d, j) = h_rows(d, j)
                end do
            end do
        end do
        !$omp end do

        deallocate(h_rows)
        !$omp end parallel

        ! Correcao (+1 na diagonal) para dominios externos ilimitados
        if (H_mat(4, 4) < 0.0_dp) then
            do j = 1, ndof
                H_mat(j, j) = H_mat(j, j) + 1.0_dp
            end do
        end if
    end subroutine assemble_hg_matrices


    ! --------------------------------------------------------------------------
    ! Aplica as condicoes de contorno (bc_type = 0 primaria, bc_type = 1 secundaria)
    ! para cada grau de liberdade d = 1..4 (x, y, z, theta/q_n), formando o sistema
    ! linear real [A]{x} = {b} com escalonamento fisico:
    !   - colunas de tracao desconhecida escalonadas por rge (G)
    !   - colunas de fluxo desconhecido escalonadas por kt (k_t)
    ! --------------------------------------------------------------------------
    subroutine apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs)
        type(bem_model_t), intent(in)  :: model
        real(dp),          intent(in)  :: H_mat(:,:)
        real(dp),          intent(in)  :: G_mat(:,:,:)
        real(dp),          intent(out) :: A_mat(:,:)
        real(dp),          intent(out) :: rhs(:)

        logical,  allocatable :: is_u_prescribed(:,:)
        real(dp), allocatable :: u_prescribed(:,:)
        real(dp) :: scale_sec(NDOF_NODE)
        integer  :: ie, k, j, d, ncone, col_a, col_g

        allocate(is_u_prescribed(NDOF_NODE, model%n_nodes))
        allocate(u_prescribed(NDOF_NODE, model%n_nodes))

        is_u_prescribed = .false.
        u_prescribed    = 0.0_dp
        A_mat           = 0.0_dp
        rhs             = 0.0_dp

        scale_sec(1:3) = model%rge
        scale_sec(4)   = model%kt

        ! Passo 1: Identifica nos com variavel primaria prescrita em cada DOF
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            do d = 1, NDOF_NODE
                if (model%bc_type(d, ie) < 0 .or. model%bc_type(d, ie) > 1) then
                    write(stderr, '(A, I0, A, I0, A, I0)') &
                        "ERRO: Codigo bc_type invalido no elemento ", ie, &
                        ", DOF ", d, ": ", model%bc_type(d, ie)
                    error stop 1
                else if (model%bc_type(d, ie) == 0) then
                    do k = 1, ncone
                        j = model%elem_conn(k, ie)
                        is_u_prescribed(d, j) = .true.
                        u_prescribed(d, j)    = model%bc_val(d, k, ie)
                    end do
                end if
            end do
        end do

        ! Passo 2: Distribui as colunas de [H]{u} entre [A] e {b}
        do j = 1, model%n_nodes
            do d = 1, NDOF_NODE
                col_a = NDOF_NODE * (j - 1) + d
                if (is_u_prescribed(d, j)) then
                    rhs(:) = rhs(:) - H_mat(:, col_a) * u_prescribed(d, j)
                else
                    A_mat(:, col_a) = A_mat(:, col_a) + H_mat(:, col_a)
                end if
            end do
        end do

        ! Passo 3: Distribui as colunas de [G]{t} entre [A] e {b}
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            do d = 1, NDOF_NODE
                if (model%bc_type(d, ie) == 0) then
                    ! Primaria prescrita -> secundaria e incognita escalonada por scale_sec(d)
                    do k = 1, ncone
                        j     = model%elem_conn(k, ie)
                        col_a = NDOF_NODE * (j - 1) + d
                        col_g = NDOF_NODE * (k - 1) + d
                        A_mat(:, col_a) = A_mat(:, col_a) - G_mat(:, col_g, ie) * scale_sec(d)
                    end do
                else
                    ! Secundaria prescrita -> termo conhecido somado ao lado direito {b}
                    do k = 1, ncone
                        col_g  = NDOF_NODE * (k - 1) + d
                        rhs(:) = rhs(:) + G_mat(:, col_g, ie) * model%bc_val(d, k, ie)
                    end do
                end if
            end do
        end do

        deallocate(is_u_prescribed, u_prescribed)
    end subroutine apply_boundary_conditions

end module bem_assembly


! ==============================================================================
! MODULO: bem_solver
!   Resolucao do sistema algebrico linear real [A]{x} = {b} via LAPACK DGESV
!   com equilibracao bilateral linha/coluna por norma infinito e restricao
!   ortogonal automatica dos ate 6 modos de corpo rigido 3D (e eventual modo
!   termico constante) para problemas autoequilibrados de tracao/fluxo puro.
! ==============================================================================
module bem_solver
    use bem_constants, only: dp, stderr, NDOF_NODE
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    implicit none
    private
    public :: solve_linear_system_lapack, solve_thermoelastic_system_3d

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            use, intrinsic :: iso_fortran_env, only: real64
            implicit none
            integer,      intent(in)    :: n, nrhs, lda, ldb
            integer,      intent(out)   :: ipiv(n), info
            real(real64), intent(inout) :: a(lda, *), b(ldb, *)
        end subroutine dgesv
    end interface

contains

    ! --------------------------------------------------------------------------
    ! Resolve [A]{x} = {b} in-place via equilibracao bilateral linha/coluna por
    ! norma infinito seguida de fatoracao LU com pivoteamento parcial (DGESV):
    !     (D_r * A * D_c) * z = D_r * b,     x = D_c * z
    ! --------------------------------------------------------------------------
    subroutine solve_linear_system_lapack(A, b, n)
        integer,  intent(in)    :: n
        real(dp), intent(inout) :: A(n, n)
        real(dp), intent(inout) :: b(n)

        integer,  allocatable :: ipiv(:)
        real(dp), allocatable :: row_scale(:), col_scale(:)
        real(dp) :: row_max, col_max
        integer  :: i, j, info

        allocate(ipiv(n), row_scale(n), col_scale(n))

        ! 1. Equilibracao das linhas pela norma infinito de cada equacao
        do i = 1, n
            row_max      = maxval(abs(A(i, 1:n)))
            row_scale(i) = merge(1.0_dp / row_max, 1.0_dp, row_max > tiny(1.0_dp))
        end do

        do j = 1, n
            do i = 1, n
                A(i, j) = A(i, j) * row_scale(i)
            end do
        end do
        do i = 1, n
            b(i) = b(i) * row_scale(i)
        end do

        ! 2. Equilibracao das colunas pela norma infinito apos escalonamento das linhas
        do j = 1, n
            col_max      = maxval(abs(A(1:n, j)))
            col_scale(j) = merge(1.0_dp / col_max, 1.0_dp, col_max > tiny(1.0_dp))
            do i = 1, n
                A(i, j) = A(i, j) * col_scale(j)
            end do
        end do

        ! 3. Resolucao via LAPACK DGESV
        call dgesv(n, 1, A, n, ipiv, b, n, info)

        if (info < 0) then
            deallocate(ipiv, row_scale, col_scale)
            write(stderr, '(A, I0, A)') &
                "ERRO LAPACK DGESV: Argumento na posicao ", -info, " possui valor invalido!"
            error stop 1
        else if (info > 0) then
            deallocate(ipiv, row_scale, col_scale)
            write(stderr, '(A, I0, A, I0, A)') &
                "ERRO LAPACK DGESV: Matriz singular! Fator U(", info, ",", info, ") = 0."
            error stop 1
        end if

        ! 4. Recupera x = D_c * z
        do j = 1, n
            b(j) = b(j) * col_scale(j)
        end do

        deallocate(ipiv, row_scale, col_scale)
    end subroutine solve_linear_system_lapack


    ! --------------------------------------------------------------------------
    ! Diagonalizacao de Jacobi para matriz real simetrica m x m (usada para
    ! identificar os modos livres de corpo rigido 3D na matriz de Gram 6x6).
    ! --------------------------------------------------------------------------
    pure subroutine jacobi_sym_nxn(m, a_in, evals, evecs)
        integer,  intent(in)  :: m
        real(dp), intent(in)  :: a_in(m, m)
        real(dp), intent(out) :: evals(m), evecs(m, m)

        real(dp) :: a(m, m), c, s, tau, t, off_max, diag_sum, app, aqq, apq, vip, viq
        integer  :: iter, p, q, p_idx, q_idx, i

        a     = a_in
        evecs = 0.0_dp
        do i = 1, m
            evecs(i, i) = 1.0_dp
        end do

        do iter = 1, 80
            p       = 1
            q       = 2
            off_max = 0.0_dp
            diag_sum = 0.0_dp
            do p_idx = 1, m
                diag_sum = diag_sum + abs(a(p_idx, p_idx))
                do q_idx = p_idx + 1, m
                    if (abs(a(p_idx, q_idx)) > off_max) then
                        off_max = abs(a(p_idx, q_idx))
                        p       = p_idx
                        q       = q_idx
                    end if
                end do
            end do

            if (off_max <= 1.0e-15_dp * max(diag_sum, 1.0_dp)) exit

            apq = a(p, q)
            app = a(p, p)
            aqq = a(q, q)
            tau = (aqq - app) / (2.0_dp * apq)
            if (tau >= 0.0_dp) then
                t =  1.0_dp / (tau + hypot(1.0_dp, tau))
            else
                t = -1.0_dp / (-tau + hypot(1.0_dp, tau))
            end if
            c = 1.0_dp / hypot(1.0_dp, t)
            s = t * c

            a(p, p) = app - t * apq
            a(q, q) = aqq + t * apq
            a(p, q) = 0.0_dp
            a(q, p) = 0.0_dp

            do i = 1, m
                if (i /= p .and. i /= q) then
                    vip     = a(i, p)
                    viq     = a(i, q)
                    a(i, p) = c * vip - s * viq
                    a(p, i) = a(i, p)
                    a(i, q) = s * vip + c * viq
                    a(q, i) = a(i, q)
                end if
            end do

            do i = 1, m
                vip         = evecs(i, p)
                viq         = evecs(i, q)
                evecs(i, p) = c * vip - s * viq
                evecs(i, q) = s * vip + c * viq
            end do
        end do

        do i = 1, m
            evals(i) = a(i, i)
        end do
    end subroutine jacobi_sym_nxn


    ! --------------------------------------------------------------------------
    ! Resolve o sistema termoelastoestatico global 4*N x 4*N:
    !   - Se as CCs bloqueiam os 6 modos de corpo rigido 3D e ha ao menos uma
    !     temperatura prescrita, resolve diretamente via DGESV equilibrado.
    !   - Caso o problema seja de tracao pura (ou parcialmente vinculado) e/ou
    !     Neumann termico puro, impoe exatamente ortogonalidade integral aos
    !     modos livres via sistema orlado com multiplicadores de Lagrange.
    ! --------------------------------------------------------------------------
    subroutine solve_thermoelastic_system_3d(model, elem_gauss, A_mat, rhs_sol)
        type(bem_model_t),       intent(in)    :: model
        type(elem_gauss_data_t), intent(in)    :: elem_gauss(:)
        real(dp),                intent(inout) :: A_mat(:,:)
        real(dp),                intent(inout) :: rhs_sol(:)

        integer :: n, ndof, ie, k, j, d, gp, m, m2, ncone, n_rbm, n_th_null, n_aug, col
        real(dp) :: area_tot, xc(3), rc, rhat(3), v_mode(3, 6)
        real(dp) :: g_fix(6, 6), evals(6), evecs(6, 6), ref_eval, coef(6), w_norm
        logical,  allocatable :: is_u_presc(:,:)
        real(dp), allocatable :: node_area(:), r_cols(:,:), w_cols(:,:), aug_mat(:,:), aug_rhs(:)

        n    = model%n_nodes
        ndof = NDOF_NODE * n

        allocate(is_u_presc(NDOF_NODE, n), node_area(n))
        is_u_presc = .false.
        node_area  = 0.0_dp

        ! Identifica nos com primaria prescrita e calcula area tributaria de cada no
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            do d = 1, NDOF_NODE
                if (model%bc_type(d, ie) == 0) then
                    do k = 1, ncone
                        is_u_presc(d, model%elem_conn(k, ie)) = .true.
                    end do
                end if
            end do
            do gp = 1, elem_gauss(ie)%n_gp
                do k = 1, ncone
                    j            = model%elem_conn(k, ie)
                    node_area(j) = node_area(j) + abs(elem_gauss(ie)%shape_fn(k, gp)) * &
                                                  elem_gauss(ie)%weight_jac(gp)
                end do
            end do
        end do

        n_th_null = merge(0, 1, any(is_u_presc(4, :)))

        area_tot = max(sum(node_area), tiny(1.0_dp))
        xc = 0.0_dp
        do j = 1, n
            xc = xc + node_area(j) * model%node_coords(:, j)
        end do
        xc = xc / area_tot

        rc = 0.0_dp
        do j = 1, n
            rc = max(rc, norm2(model%node_coords(:, j) - xc))
        end do
        if (rc <= tiny(1.0_dp)) rc = 1.0_dp

        ! Matriz de Gram 6x6 das restricoes cinematicas sobre os 6 modos de corpo rigido 3D
        g_fix = 0.0_dp
        do j = 1, n
            rhat = (model%node_coords(:, j) - xc) / rc
            v_mode(:, 1) = [ 1.0_dp,   0.0_dp,   0.0_dp  ]
            v_mode(:, 2) = [ 0.0_dp,   1.0_dp,   0.0_dp  ]
            v_mode(:, 3) = [ 0.0_dp,   0.0_dp,   1.0_dp  ]
            v_mode(:, 4) = [ 0.0_dp,  -rhat(3),  rhat(2) ]
            v_mode(:, 5) = [ rhat(3),  0.0_dp,  -rhat(1) ]
            v_mode(:, 6) = [-rhat(2),  rhat(1),  0.0_dp  ]

            do d = 1, 3
                if (is_u_presc(d, j)) then
                    do m2 = 1, 6
                        do m = 1, 6
                            g_fix(m, m2) = g_fix(m, m2) + node_area(j) * v_mode(d, m) * v_mode(d, m2)
                        end do
                    end do
                end if
            end do
        end do

        call jacobi_sym_nxn(6, g_fix, evals, evecs)
        ref_eval = max(maxval(evals), area_tot)
        n_rbm    = count(evals <= 1.0e-10_dp * ref_eval)

        ! Caso padrao bem vinculado: resolve diretamente sem orlamento
        if (n_rbm == 0 .and. n_th_null == 0) then
            deallocate(is_u_presc, node_area)
            call solve_linear_system_lapack(A_mat, rhs_sol, ndof)
            return
        end if

        ! Sistema orlado impondo ortogonalidade aos modos livres de corpo rigido / termico
        n_aug = n_rbm + n_th_null
        allocate(r_cols(ndof, n_aug), w_cols(ndof, n_aug))
        r_cols = 0.0_dp
        w_cols = 0.0_dp

        col = 0
        do m = 1, 6
            if (evals(m) <= 1.0e-10_dp * ref_eval) then
                col  = col + 1
                coef = evecs(:, m)
                do j = 1, n
                    rhat = (model%node_coords(:, j) - xc) / rc
                    v_mode(:, 1) = [ 1.0_dp,   0.0_dp,   0.0_dp  ]
                    v_mode(:, 2) = [ 0.0_dp,   1.0_dp,   0.0_dp  ]
                    v_mode(:, 3) = [ 0.0_dp,   0.0_dp,   1.0_dp  ]
                    v_mode(:, 4) = [ 0.0_dp,  -rhat(3),  rhat(2) ]
                    v_mode(:, 5) = [ rhat(3),  0.0_dp,  -rhat(1) ]
                    v_mode(:, 6) = [-rhat(2),  rhat(1),  0.0_dp  ]

                    do d = 1, 3
                        w_cols(NDOF_NODE * (j - 1) + d, col) = dot_product(v_mode(d, :), coef)
                        if (.not. is_u_presc(d, j)) then
                            r_cols(NDOF_NODE * (j - 1) + d, col) = &
                                (node_area(j) / area_tot) * w_cols(NDOF_NODE * (j - 1) + d, col)
                        end if
                    end do
                end do
                w_norm = norm2(w_cols(:, col))
                if (w_norm > tiny(1.0_dp)) w_cols(:, col) = w_cols(:, col) / w_norm
            end if
        end do

        if (n_th_null == 1) then
            col = n_aug
            do j = 1, n
                w_cols(NDOF_NODE * j, col) = 1.0_dp
                r_cols(NDOF_NODE * j, col) = node_area(j) / area_tot
            end do
            w_norm = norm2(w_cols(:, col))
            if (w_norm > tiny(1.0_dp)) w_cols(:, col) = w_cols(:, col) / w_norm
        end if

        allocate(aug_mat(ndof + n_aug, ndof + n_aug), aug_rhs(ndof + n_aug))
        aug_mat = 0.0_dp
        aug_rhs = 0.0_dp

        aug_mat(1:ndof, 1:ndof)                 = A_mat(1:ndof, 1:ndof)
        aug_mat(1:ndof, ndof + 1 : ndof + n_aug) = w_cols(1:ndof, 1:n_aug)
        aug_mat(ndof + 1 : ndof + n_aug, 1:ndof) = transpose(r_cols(1:ndof, 1:n_aug))
        aug_rhs(1:ndof)                         = rhs_sol(1:ndof)

        call solve_linear_system_lapack(aug_mat, aug_rhs, ndof + n_aug)
        rhs_sol(1:ndof) = aug_rhs(1:ndof)

        deallocate(is_u_presc, node_area, r_cols, w_cols, aug_mat, aug_rhs)
    end subroutine solve_thermoelastic_system_3d

end module bem_solver


! ==============================================================================
! MODULO: bem_stress
!   Recuperacao de tensoes no contorno pelo Metodo Traction-Recovery 3D
!   generalizado para a lei constitutiva de Duhamel-Neumann (com parcela
!   termica -gamma_t * theta * delta_ij), tensoes principais (Cardano) e
!   tensao equivalente de von Mises, e calculo paralelo com quadratura
!   adaptativa de todos os campos nos pontos internos (u, theta, q, sigma).
!
!   Ordenacao de Cauchy adotada em todo o modulo:
!     1 = sigma_xx, 2 = sigma_yy, 3 = sigma_zz,
!     4 = sigma_xy, 5 = sigma_yz, 6 = sigma_zx
! ==============================================================================
module bem_stress
    use bem_constants, only: dp, PI, FOUR_PI, EIGHT_PI, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_geometry,  only: eval_shape_functions, surface_point_and_normal
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Wrapper didatico para funcoes de forma e derivadas intrinsecas (mantendo
    ! compatibilidade de nomenclatura com BEM3D_elastostatic/stress_mod.f90).
    ! --------------------------------------------------------------------------
    pure subroutine shape_deriv_lagrange(ncone, g1, g2, ff, fd1, fd2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: g1, g2
        real(dp), intent(out) :: ff(MAX_ELEM_NODES), fd1(MAX_ELEM_NODES), fd2(MAX_ELEM_NODES)

        call eval_shape_functions(ncone, g1, g2, ff, fd1, fd2)
    end subroutine shape_deriv_lagrange


    ! --------------------------------------------------------------------------
    ! Calcula a triade ortonormal local (e1, e2, e3 = n) armazenada nas linhas
    ! de L(3,3) e a matriz de transformacao superficial CL(2,2) (Gao & Davies,
    ! Eq. 4.71) que relaciona derivadas intrinsecas as derivadas cartesianas
    ! locais no plano tangente.
    ! --------------------------------------------------------------------------
    pure subroutine axes_cos_lagrange(ncone, fd1, fd2, coords, L, CL, v1, v2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: fd1(MAX_ELEM_NODES), fd2(MAX_ELEM_NODES)
        real(dp), intent(in)  :: coords(3, MAX_ELEM_NODES)
        real(dp), intent(out) :: L(3, 3), CL(2, 2), v1, v2

        real(dp) :: g1(3), g2(3), g3(3), jcb, cos_th, sin_th
        integer  :: a, i

        g1 = 0.0_dp
        g2 = 0.0_dp
        do a = 1, ncone
            do i = 1, 3
                g1(i) = g1(i) + fd1(a) * coords(i, a)
                g2(i) = g2(i) + fd2(a) * coords(i, a)
            end do
        end do

        v1 = norm2(g1)
        v2 = norm2(g2)

        g3(1) = g1(2) * g2(3) - g1(3) * g2(2)
        g3(2) = g1(3) * g2(1) - g1(1) * g2(3)
        g3(3) = g1(1) * g2(2) - g1(2) * g2(1)
        jcb   = norm2(g3)

        ! Linha 3: normal unitaria externa e3
        L(3, 1:3) = g3(1:3) / jcb
        ! Linha 1: tangente unitaria e1
        L(1, 1:3) = g1(1:3) / v1
        ! Linha 2: tangente unitaria e2 = e3 x e1
        L(2, 1) = L(3, 2) * L(1, 3) - L(3, 3) * L(1, 2)
        L(2, 2) = L(3, 3) * L(1, 1) - L(3, 1) * L(1, 3)
        L(2, 3) = L(3, 1) * L(1, 2) - L(3, 2) * L(1, 1)

        cos_th = dot_product(g1, g2) / (v1 * v2)
        cos_th = max(-1.0_dp, min(1.0_dp, cos_th))
        sin_th = max(1.0e-12_dp, sqrt(max(0.0_dp, 1.0_dp - cos_th**2)))

        CL(1, 1) =  1.0_dp / v1
        CL(1, 2) = -cos_th / (v1 * sin_th)
        CL(2, 1) =  0.0_dp
        CL(2, 2) =  1.0_dp / (v2 * sin_th)
    end subroutine axes_cos_lagrange


    ! --------------------------------------------------------------------------
    ! Avalia o tensor de tensoes termoelasticas totais de Cauchy em todos os
    ! nos do elemento de contorno 'ie' pelo Metodo Traction-Recovery 3D:
    !   - Componentes fora do plano: S'_13 = t'_1, S'_23 = t'_2, S'_33 = t'_3
    !     (t ja e a tracao termoelastica total, incluindo -gamma_t * theta * n)
    !   - Componentes no plano tangente pela lei 3D de Duhamel-Neumann:
    !       S'_11 = c_eps*eps'_11 + c_nu*eps'_22 + c_sig3*S'_33 - c_th*theta
    !       S'_22 = c_eps*eps'_22 + c_nu*eps'_11 + c_sig3*S'_33 - c_th*theta
    !       S'_12 = 2 * G * eps'_12
    !     onde c_th = 2*G*beta_t = E*alpha_t/(1 - nu) = gamma_t*(1 - 2*nu)/(1 - nu).
    ! --------------------------------------------------------------------------
    pure subroutine boundary_stresses_elem(model, ie, u_node, theta_node, t_elem, sig_elem)
        type(bem_model_t), intent(in)  :: model
        integer,           intent(in)  :: ie
        real(dp),          intent(in)  :: u_node(:,:)
        real(dp),          intent(in)  :: theta_node(:)
        real(dp),          intent(in)  :: t_elem(:,:,:)
        real(dp),          intent(out) :: sig_elem(6, MAX_ELEM_NODES)

        integer  :: ncone, k, a, ik
        real(dp) :: coords(3, MAX_ELEM_NODES), u_elem(3, MAX_ELEM_NODES), t_el(3, MAX_ELEM_NODES)
        real(dp) :: th_elem(MAX_ELEM_NODES)
        real(dp) :: gi1(MAX_ELEM_NODES), gi2(MAX_ELEM_NODES), g1, g2
        real(dp) :: ff(MAX_ELEM_NODES), fd1(MAX_ELEM_NODES), fd2(MAX_ELEM_NODES)
        real(dp) :: L(3, 3), CL(2, 2), v1, v2
        real(dp) :: dN_dx1(MAX_ELEM_NODES), dN_dx2(MAX_ELEM_NODES)
        real(dp) :: u_loc(3, MAX_ELEM_NODES), t_loc(3)
        real(dp) :: u1_1, u2_2, u1_2, u2_1, eps11, eps22, eps12, theta_k
        real(dp) :: S_loc(3, 3), S_glob(3, 3)
        real(dp) :: c_eps, c_nu, c_sig3, c_th

        ncone    = model%elem_num_nodes(ie)
        sig_elem = 0.0_dp
        coords   = 0.0_dp
        u_elem   = 0.0_dp
        t_el     = 0.0_dp
        th_elem  = 0.0_dp

        do a = 1, ncone
            ik            = model%elem_conn(a, ie)
            coords(:, a)  = model%node_coords(:, ik)
            u_elem(:, a)  = u_node(:, ik)
            th_elem(a)    = theta_node(ik)
            t_el(:, a)    = t_elem(:, a, ie)
        end do

        if (ncone == 9) then
            gi1 = [-1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, -1.0_dp, 0.0_dp]
            gi2 = [-1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp, 1.0_dp, 1.0_dp,  1.0_dp,  0.0_dp, 0.0_dp]
        else
            gi1 = 0.0_dp
            gi2 = 0.0_dp
            gi1(1:6) = [1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp]
            gi2(1:6) = [0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp]
        end if

        ! Constantes termoelasticas de Duhamel-Neumann no plano tangente local
        c_eps  = 2.0_dp * model%rge / (1.0_dp - model%xnu)
        c_nu   = 2.0_dp * model%rge * model%xnu / (1.0_dp - model%xnu)
        c_sig3 = model%xnu / (1.0_dp - model%xnu)
        c_th   = 2.0_dp * model%rge * model%beta_t

        do k = 1, ncone
            g1 = gi1(k)
            g2 = gi2(k)

            call shape_deriv_lagrange(ncone, g1, g2, ff, fd1, fd2)
            call axes_cos_lagrange(ncone, fd1, fd2, coords, L, CL, v1, v2)

            do a = 1, ncone
                dN_dx1(a) = CL(1, 1) * fd1(a) + CL(2, 1) * fd2(a)
                dN_dx2(a) = CL(1, 2) * fd1(a) + CL(2, 2) * fd2(a)
            end do

            do a = 1, ncone
                u_loc(1, a) = dot_product(L(1, :), u_elem(:, a))
                u_loc(2, a) = dot_product(L(2, :), u_elem(:, a))
                u_loc(3, a) = dot_product(L(3, :), u_elem(:, a))
            end do

            u1_1 = 0.0_dp; u2_2 = 0.0_dp; u1_2 = 0.0_dp; u2_1 = 0.0_dp
            do a = 1, ncone
                u1_1 = u1_1 + dN_dx1(a) * u_loc(1, a)
                u2_2 = u2_2 + dN_dx2(a) * u_loc(2, a)
                u1_2 = u1_2 + dN_dx2(a) * u_loc(1, a)
                u2_1 = u2_1 + dN_dx1(a) * u_loc(2, a)
            end do

            eps11   = u1_1
            eps22   = u2_2
            eps12   = 0.5_dp * (u1_2 + u2_1)
            theta_k = th_elem(k)

            t_loc(1) = dot_product(L(1, :), t_el(:, k))
            t_loc(2) = dot_product(L(2, :), t_el(:, k))
            t_loc(3) = dot_product(L(3, :), t_el(:, k))

            S_loc(1, 3) = t_loc(1); S_loc(3, 1) = t_loc(1)
            S_loc(2, 3) = t_loc(2); S_loc(3, 2) = t_loc(2)
            S_loc(3, 3) = t_loc(3)

            S_loc(1, 1) = c_eps * eps11 + c_nu * eps22 + c_sig3 * S_loc(3, 3) - c_th * theta_k
            S_loc(2, 2) = c_eps * eps22 + c_nu * eps11 + c_sig3 * S_loc(3, 3) - c_th * theta_k
            S_loc(1, 2) = 2.0_dp * model%rge * eps12
            S_loc(2, 1) = S_loc(1, 2)

            S_glob = matmul(transpose(L), matmul(S_loc, L))

            sig_elem(1, k) = S_glob(1, 1)
            sig_elem(2, k) = S_glob(2, 2)
            sig_elem(3, k) = S_glob(3, 3)
            sig_elem(4, k) = 0.5_dp * (S_glob(1, 2) + S_glob(2, 1))
            sig_elem(5, k) = 0.5_dp * (S_glob(2, 3) + S_glob(3, 2))
            sig_elem(6, k) = 0.5_dp * (S_glob(3, 1) + S_glob(1, 3))
        end do
    end subroutine boundary_stresses_elem


    ! --------------------------------------------------------------------------
    ! Calcula a tensao equivalente de von Mises e as 3 tensoes principais
    ! ordenadas decrescentemente (sigma_1 >= sigma_2 >= sigma_3) via formula
    ! analitica exata de Cardano.
    ! --------------------------------------------------------------------------
    pure subroutine calc_principal_and_vm(sig, sig_prin, sig_vm)
        real(dp), intent(in)  :: sig(6)
        real(dp), intent(out) :: sig_prin(3), sig_vm

        real(dp) :: sxx, syy, szz, sxy, syz, szx
        real(dp) :: i1, q, p_xx, p_yy, p_zz, j2, j3, r, phi, cos_3phi, tmp
        real(dp), parameter :: tol = 1.0e-22_dp

        sxx = sig(1); syy = sig(2); szz = sig(3)
        sxy = sig(4); syz = sig(5); szx = sig(6)

        sig_vm = sqrt(max(0.0_dp, 0.5_dp * ((sxx - syy)**2 + (syy - szz)**2 + (szz - sxx)**2 + &
                                            6.0_dp * (sxy**2 + syz**2 + szx**2))))

        i1   = sxx + syy + szz
        q    = i1 / 3.0_dp
        p_xx = sxx - q
        p_yy = syy - q
        p_zz = szz - q

        j2 = 0.5_dp * (p_xx**2 + p_yy**2 + p_zz**2) + sxy**2 + syz**2 + szx**2

        if (j2 <= tol * (i1**2 + 1.0_dp)) then
            sig_prin = q
        else
            j3 = p_xx * (p_yy * p_zz - syz**2) - &
                 sxy  * (sxy  * p_zz - syz * szx) + &
                 szx  * (sxy  * syz  - p_yy * szx)

            r        = sqrt(4.0_dp * j2 / 3.0_dp)
            cos_3phi = max(-1.0_dp, min(1.0_dp, 4.0_dp * j3 / (r**3)))
            phi      = acos(cos_3phi) / 3.0_dp

            sig_prin(1) = q + r * cos(phi)
            sig_prin(3) = q + r * cos(phi + 2.0_dp * PI / 3.0_dp)
            sig_prin(2) = 3.0_dp * q - sig_prin(1) - sig_prin(3)

            if (sig_prin(1) < sig_prin(2)) then
                tmp = sig_prin(1); sig_prin(1) = sig_prin(2); sig_prin(2) = tmp
            end if
            if (sig_prin(2) < sig_prin(3)) then
                tmp = sig_prin(2); sig_prin(2) = sig_prin(3); sig_prin(3) = tmp
            end if
            if (sig_prin(1) < sig_prin(2)) then
                tmp = sig_prin(1); sig_prin(1) = sig_prin(2); sig_prin(2) = tmp
            end if
        end if
    end subroutine calc_principal_and_vm


    ! --------------------------------------------------------------------------
    ! Calcula em paralelo (OpenMP) as tensoes por elemento (sigma_elem), as
    ! medias nodais (sigma_node), as tensoes principais e a tensao equivalente
    ! de von Mises em todo o contorno.
    ! --------------------------------------------------------------------------
    subroutine compute_boundary_stresses(model, u_node, theta_node, t_elem, &
                                         sigma_elem, sigma_node, sigma_principal, sigma_vm)
        type(bem_model_t), intent(in)  :: model
        real(dp),          intent(in)  :: u_node(:,:)
        real(dp),          intent(in)  :: theta_node(:)
        real(dp),          intent(in)  :: t_elem(:,:,:)
        real(dp),          intent(out) :: sigma_elem(:,:,:)
        real(dp),          intent(out) :: sigma_node(:,:)
        real(dp),          intent(out) :: sigma_principal(:,:)
        real(dp),          intent(out) :: sigma_vm(:)

        integer :: ie, k, in_idx, j, n_shared

        sigma_elem      = 0.0_dp
        sigma_node      = 0.0_dp
        sigma_principal = 0.0_dp
        sigma_vm        = 0.0_dp

        !$omp parallel do default(none) &
        !$omp shared(model, u_node, theta_node, t_elem, sigma_elem) &
        !$omp private(ie) schedule(dynamic)
        do ie = 1, model%n_elem
            call boundary_stresses_elem(model, ie, u_node, theta_node, t_elem, sigma_elem(:, :, ie))
        end do
        !$omp end parallel do

        do in_idx = 1, model%n_nodes
            n_shared = model%node_elem_count(in_idx)
            if (n_shared > 0) then
                do j = 1, n_shared
                    ie = model%node_elements(j, in_idx)
                    do k = 1, model%elem_num_nodes(ie)
                        if (model%elem_conn(k, ie) == in_idx) then
                            sigma_node(:, in_idx) = sigma_node(:, in_idx) + sigma_elem(:, k, ie)
                            exit
                        end if
                    end do
                end do
                sigma_node(:, in_idx) = sigma_node(:, in_idx) / real(n_shared, dp)
            end if
            call calc_principal_and_vm(sigma_node(:, in_idx), sigma_principal(:, in_idx), sigma_vm(in_idx))
        end do
    end subroutine compute_boundary_stresses


    ! --------------------------------------------------------------------------
    ! Gera pontos e pesos de Gauss-Legendre 1D de ordem arbitraria em [-1, 1]
    ! (usado na quadratura adaptativa de alta ordem para pontos internos).
    ! --------------------------------------------------------------------------
    pure subroutine gauss_legendre_1d(n_pts, x_gl, w_gl)
        integer,  intent(in)  :: n_pts
        real(dp), intent(out) :: x_gl(n_pts), w_gl(n_pts)

        integer  :: i, j, m_half, iter
        real(dp) :: z, z1, p1, p2, p3, pp

        m_half = (n_pts + 1) / 2
        do i = 1, m_half
            z = cos(PI * (real(i, dp) - 0.25_dp) / (real(n_pts, dp) + 0.5_dp))
            do iter = 1, 100
                p1 = 1.0_dp
                p2 = 0.0_dp
                do j = 1, n_pts
                    p3 = p2
                    p2 = p1
                    p1 = ((2.0_dp * real(j, dp) - 1.0_dp) * z * p2 - real(j - 1, dp) * p3) / real(j, dp)
                end do
                pp = real(n_pts, dp) * (z * p1 - p2) / (z * z - 1.0_dp)
                z1 = z
                z  = z1 - p1 / pp
                if (abs(z - z1) <= 1.0e-15_dp) exit
            end do
            x_gl(i)             = -z
            x_gl(n_pts + 1 - i) =  z
            w_gl(i)             = 2.0_dp / ((1.0_dp - z * z) * pp * pp)
            w_gl(n_pts + 1 - i) = w_gl(i)
        end do
    end subroutine gauss_legendre_1d


    ! --------------------------------------------------------------------------
    ! Acumula em um ponto interno (xi_x, xi_y, xi_z) todas as contribuicoes
    ! integrais 3D (Somigliana elastica + Rizzo-Shippy termica + Fourier/Laplace)
    ! sobre uma fatia [g_start, g_end] de pontos de Gauss pre-ponderados:
    !   - u_acc(3)   : deslocamentos internos (u_x, u_y, u_z)
    !   - th_acc     : variacao de temperatura interna theta
    !   - q_acc(3)   : vetor fluxo de calor interno (q_x, q_y, q_z)
    !   - sig_acc(6) : parcela integral de tensoes (o termo livre constitutivo
    !                  -gamma_t * theta(xi) * delta_ij e somado apos o loop)
    ! --------------------------------------------------------------------------
    pure subroutine accumulate_thermoelastic_range(g_start, g_end, gx, gy, gz, gnx, gny, gnz, &
                                                   gu, gt, gth, gqn, xi_x, xi_y, xi_z, &
                                                   model, u_acc, th_acc, q_acc, sig_acc)
        integer,           intent(in)    :: g_start, g_end
        real(dp),          intent(in)    :: gx(:), gy(:), gz(:), gnx(:), gny(:), gnz(:)
        real(dp),          intent(in)    :: gu(:,:), gt(:,:), gth(:), gqn(:)
        real(dp),          intent(in)    :: xi_x, xi_y, xi_z
        type(bem_model_t), intent(in)    :: model
        real(dp),          intent(inout) :: u_acc(3), th_acc, q_acc(3), sig_acc(6)

        integer  :: igp
        real(dp) :: rx, ry, rz, r2, r, inv_r, inv_r2, inv_r3
        real(dp) :: rd1, rd2, rd3, n1, n2, n3, rdn
        real(dp) :: tu1, tu2, tu3, tt1, tt2, tt3, thw, qnw
        real(dp) :: rdt, rdu, nu_val
        real(dp) :: nu, c4, c6, pr4
        real(dp) :: const_U, const_T, const_D, const_S
        real(dp) :: const_P, const_Q, const_Dth, const_Sth
        real(dp) :: const_U44, const_T44, const_qU, const_qT
        real(dp) :: fac_U, fac_T, fac_D, fac_S, fac_Q, fac_Dth, fac_Sth
        real(dp) :: D_xx, D_yy, D_zz, D_xy, D_yz, D_zx
        real(dp) :: S_xx, S_yy, S_zz, S_xy, S_yz, S_zx

        nu  = model%xnu
        c4  = model%c4
        c6  = model%c6
        pr4 = 1.0_dp - 4.0_dp * nu

        const_U   =  model%c3
        const_T   =  model%c5
        const_D   =  1.0_dp / (EIGHT_PI * (1.0_dp - nu))
        const_S   =  model%rge / (FOUR_PI * (1.0_dp - nu))
        const_P   =  model%beta_t / (EIGHT_PI * model%kt)
        const_Q   = -model%beta_t / EIGHT_PI
        const_Dth = -model%gamma_t / (EIGHT_PI * model%kt * (1.0_dp - nu))
        const_Sth = -model%gamma_t / (EIGHT_PI * (1.0_dp - nu))
        const_U44 = -1.0_dp / (FOUR_PI * model%kt)
        const_T44 = -1.0_dp / FOUR_PI
        const_qU  =  1.0_dp / FOUR_PI
        const_qT  =  model%kt / FOUR_PI

        do igp = g_start, g_end
            rx     = gx(igp) - xi_x
            ry     = gy(igp) - xi_y
            rz     = gz(igp) - xi_z
            r2     = rx*rx + ry*ry + rz*rz
            r      = sqrt(r2)
            inv_r  = 1.0_dp / r
            inv_r2 = inv_r * inv_r
            inv_r3 = inv_r2 * inv_r

            rd1 = rx * inv_r
            rd2 = ry * inv_r
            rd3 = rz * inv_r

            n1  = gnx(igp)
            n2  = gny(igp)
            n3  = gnz(igp)
            rdn = rd1*n1 + rd2*n2 + rd3*n3

            tu1 = gu(1, igp); tu2 = gu(2, igp); tu3 = gu(3, igp)
            tt1 = gt(1, igp); tt2 = gt(2, igp); tt3 = gt(3, igp)
            thw = gth(igp)
            qnw = gqn(igp)

            rdt    = rd1*tt1 + rd2*tt2 + rd3*tt3
            rdu    = rd1*tu1 + rd2*tu2 + rd3*tu3
            nu_val = n1*tu1 + n2*tu2 + n3*tu3

            ! 1. Temperatura interna theta(xi) e vetor fluxo de calor q(xi) = -k_t * grad_xi(theta)
            th_acc = th_acc + (const_U44 * inv_r) * qnw - (const_T44 * rdn * inv_r2) * thw

            q_acc(1) = q_acc(1) + (const_qU * inv_r2) * rd1 * qnw - &
                                  (const_qT * inv_r3) * (3.0_dp * rd1 * rdn - n1) * thw
            q_acc(2) = q_acc(2) + (const_qU * inv_r2) * rd2 * qnw - &
                                  (const_qT * inv_r3) * (3.0_dp * rd2 * rdn - n2) * thw
            q_acc(3) = q_acc(3) + (const_qU * inv_r2) * rd3 * qnw - &
                                  (const_qT * inv_r3) * (3.0_dp * rd3 * rdn - n3) * thw

            ! 2. Deslocamento interno u(xi) (Somigliana elastica + Rizzo-Shippy termica)
            fac_U = const_U * inv_r
            fac_T = const_T * inv_r2
            fac_Q = const_Q * inv_r

            u_acc(1) = u_acc(1) + fac_U * (c4 * tt1 + rd1 * rdt) - &
                                  fac_T * (rdn * (c6 * tu1 + 3.0_dp * rd1 * rdu) + c6 * (n1 * rdu - nu_val * rd1)) + &
                                  (const_P * rd1) * qnw - fac_Q * (n1 - rd1 * rdn) * thw
            u_acc(2) = u_acc(2) + fac_U * (c4 * tt2 + rd2 * rdt) - &
                                  fac_T * (rdn * (c6 * tu2 + 3.0_dp * rd2 * rdu) + c6 * (n2 * rdu - nu_val * rd2)) + &
                                  (const_P * rd2) * qnw - fac_Q * (n2 - rd2 * rdn) * thw
            u_acc(3) = u_acc(3) + fac_U * (c4 * tt3 + rd3 * rdt) - &
                                  fac_T * (rdn * (c6 * tu3 + 3.0_dp * rd3 * rdu) + c6 * (n3 * rdu - nu_val * rd3)) + &
                                  (const_P * rd3) * qnw - fac_Q * (n3 - rd3 * rdn) * thw

            ! 3. Tensoes internas (parcela elastica D*t - S*u)
            fac_D = const_D * inv_r2
            fac_S = const_S * inv_r3

            D_xx = fac_D * (c6 * (2.0_dp * tt1 * rd1 - rdt) + 3.0_dp * rd1 * rd1 * rdt)
            D_yy = fac_D * (c6 * (2.0_dp * tt2 * rd2 - rdt) + 3.0_dp * rd2 * rd2 * rdt)
            D_zz = fac_D * (c6 * (2.0_dp * tt3 * rd3 - rdt) + 3.0_dp * rd3 * rd3 * rdt)
            D_xy = fac_D * (c6 * (tt1 * rd2 + tt2 * rd1)    + 3.0_dp * rd1 * rd2 * rdt)
            D_yz = fac_D * (c6 * (tt2 * rd3 + tt3 * rd2)    + 3.0_dp * rd2 * rd3 * rdt)
            D_zx = fac_D * (c6 * (tt3 * rd1 + tt1 * rd3)    + 3.0_dp * rd3 * rd1 * rdt)

            S_xx = fac_S * (3.0_dp * rdn * (c6 * rdu + 2.0_dp * nu * tu1 * rd1 - 5.0_dp * rd1 * rd1 * rdu) + &
                            6.0_dp * nu * rdu * n1 * rd1 + c6 * (3.0_dp * nu_val * rd1 * rd1 + 2.0_dp * n1 * tu1) - &
                            pr4 * nu_val)
            S_yy = fac_S * (3.0_dp * rdn * (c6 * rdu + 2.0_dp * nu * tu2 * rd2 - 5.0_dp * rd2 * rd2 * rdu) + &
                            6.0_dp * nu * rdu * n2 * rd2 + c6 * (3.0_dp * nu_val * rd2 * rd2 + 2.0_dp * n2 * tu2) - &
                            pr4 * nu_val)
            S_zz = fac_S * (3.0_dp * rdn * (c6 * rdu + 2.0_dp * nu * tu3 * rd3 - 5.0_dp * rd3 * rd3 * rdu) + &
                            6.0_dp * nu * rdu * n3 * rd3 + c6 * (3.0_dp * nu_val * rd3 * rd3 + 2.0_dp * n3 * tu3) - &
                            pr4 * nu_val)
            S_xy = fac_S * (3.0_dp * rdn * (nu * (tu1 * rd2 + tu2 * rd1) - 5.0_dp * rd1 * rd2 * rdu) + &
                            3.0_dp * nu * rdu * (n1 * rd2 + n2 * rd1) + &
                            c6 * (3.0_dp * nu_val * rd1 * rd2 + n1 * tu2 + n2 * tu1))
            S_yz = fac_S * (3.0_dp * rdn * (nu * (tu2 * rd3 + tu3 * rd2) - 5.0_dp * rd2 * rd3 * rdu) + &
                            3.0_dp * nu * rdu * (n2 * rd3 + n3 * rd2) + &
                            c6 * (3.0_dp * nu_val * rd2 * rd3 + n2 * tu3 + n3 * tu2))
            S_zx = fac_S * (3.0_dp * rdn * (nu * (tu3 * rd1 + tu1 * rd3) - 5.0_dp * rd3 * rd1 * rdu) + &
                            3.0_dp * nu * rdu * (n3 * rd1 + n1 * rd3) + &
                            c6 * (3.0_dp * nu_val * rd3 * rd1 + n3 * tu1 + n1 * tu3))

            ! 4. Parcela integral termica de tensoes (D_th*q_n - S_th*theta)
            fac_Dth = const_Dth * inv_r  * qnw
            fac_Sth = const_Sth * inv_r2 * thw

            sig_acc(1) = sig_acc(1) + (D_xx - S_xx) + fac_Dth * (1.0_dp - c6 * rd1 * rd1) - &
                         fac_Sth * (rdn + c6 * (2.0_dp * n1 * rd1 - 3.0_dp * rd1 * rd1 * rdn))
            sig_acc(2) = sig_acc(2) + (D_yy - S_yy) + fac_Dth * (1.0_dp - c6 * rd2 * rd2) - &
                         fac_Sth * (rdn + c6 * (2.0_dp * n2 * rd2 - 3.0_dp * rd2 * rd2 * rdn))
            sig_acc(3) = sig_acc(3) + (D_zz - S_zz) + fac_Dth * (1.0_dp - c6 * rd3 * rd3) - &
                         fac_Sth * (rdn + c6 * (2.0_dp * n3 * rd3 - 3.0_dp * rd3 * rd3 * rdn))
            sig_acc(4) = sig_acc(4) + (D_xy - S_xy) + fac_Dth * (-c6 * rd1 * rd2) - &
                         fac_Sth * (c6 * (n1 * rd2 + rd1 * n2 - 3.0_dp * rd1 * rd2 * rdn))
            sig_acc(5) = sig_acc(5) + (D_yz - S_yz) + fac_Dth * (-c6 * rd2 * rd3) - &
                         fac_Sth * (c6 * (n2 * rd3 + rd2 * n3 - 3.0_dp * rd2 * rd3 * rdn))
            sig_acc(6) = sig_acc(6) + (D_zx - S_zx) + fac_Dth * (-c6 * rd3 * rd1) - &
                         fac_Sth * (c6 * (n3 * rd1 + rd3 * n1 - 3.0_dp * rd3 * rd1 * rdn))
        end do
    end subroutine accumulate_thermoelastic_range


    ! --------------------------------------------------------------------------
    ! Avalia em paralelo (OpenMP) deslocamentos, temperatura, vetor fluxo de
    ! calor, tensor de tensoes termoelasticas totais, tensoes principais e
    ! tensao de von Mises em todos os pontos internos, usando quadratura
    ! adaptativa de alta ordem (32x32) nos elementos proximos ao ponto interno.
    ! --------------------------------------------------------------------------
    subroutine compute_internal_points(model, elem_gauss, u_node, theta_node, t_elem, qn_elem, &
                                       u_int, theta_int, q_int, sigma_int, sigma_int_prin, sigma_int_vm)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(in)  :: u_node(:,:)
        real(dp),                intent(in)  :: theta_node(:)
        real(dp),                intent(in)  :: t_elem(:,:,:)
        real(dp),                intent(in)  :: qn_elem(:,:)
        real(dp),                intent(out) :: u_int(:,:)
        real(dp),                intent(out) :: theta_int(:)
        real(dp),                intent(out) :: q_int(:,:)
        real(dp),                intent(out) :: sigma_int(:,:)
        real(dp),                intent(out) :: sigma_int_prin(:,:)
        real(dp),                intent(out) :: sigma_int_vm(:)

        integer, parameter :: npg_near = 32
        integer  :: ne, nint, ie, ip, gp, i, j, m, ik, ncone, igp, tot_gp_far, tot_gp_near
        integer  :: g_start, g_end
        real(dp) :: wg, ff_val, g1, g2, tri_jac, jac_fine, dist_c2
        real(dp) :: ug(3), tg(3), thg, qng, xg_fine(3), nrm_fine(3)
        real(dp) :: ff_loc(MAX_ELEM_NODES), fd1_loc(MAX_ELEM_NODES), fd2_loc(MAX_ELEM_NODES)
        real(dp) :: x_gl_near(npg_near), w_gl_near(npg_near)
        real(dp) :: xi_x, xi_y, xi_z, u_tmp(3), th_tmp, q_tmp(3), sig_tmp(6)

        real(dp), allocatable :: el_r2_thresh(:)
        integer,  allocatable :: far_start(:), far_end(:), near_start(:), near_end(:)
        real(dp), allocatable :: gp_x(:), gp_y(:), gp_z(:), gp_nx(:), gp_ny(:), gp_nz(:)
        real(dp), allocatable :: gp_u(:,:), gp_t(:,:), gp_th(:), gp_qn(:)
        real(dp), allocatable :: fn_x(:), fn_y(:), fn_z(:), fn_nx(:), fn_ny(:), fn_nz(:)
        real(dp), allocatable :: fn_u(:,:), fn_t(:,:), fn_th(:), fn_qn(:)

        ne   = model%n_elem
        nint = model%n_internal
        if (nint <= 0) return

        u_int          = 0.0_dp
        theta_int      = 0.0_dp
        q_int          = 0.0_dp
        sigma_int      = 0.0_dp
        sigma_int_prin = 0.0_dp
        sigma_int_vm   = 0.0_dp

        allocate(el_r2_thresh(ne), far_start(ne), far_end(ne), near_start(ne), near_end(ne))

        tot_gp_far = 0
        do ie = 1, ne
            tot_gp_far = tot_gp_far + elem_gauss(ie)%n_gp
        end do
        tot_gp_near = ne * npg_near * npg_near

        allocate(gp_x(tot_gp_far), gp_y(tot_gp_far), gp_z(tot_gp_far))
        allocate(gp_nx(tot_gp_far), gp_ny(tot_gp_far), gp_nz(tot_gp_far))
        allocate(gp_u(3, tot_gp_far), gp_t(3, tot_gp_far), gp_th(tot_gp_far), gp_qn(tot_gp_far))

        allocate(fn_x(tot_gp_near), fn_y(tot_gp_near), fn_z(tot_gp_near))
        allocate(fn_nx(tot_gp_near), fn_ny(tot_gp_near), fn_nz(tot_gp_near))
        allocate(fn_u(3, tot_gp_near), fn_t(3, tot_gp_near), fn_th(tot_gp_near), fn_qn(tot_gp_near))

        call gauss_legendre_1d(npg_near, x_gl_near, w_gl_near)

        ! 1. Pre-calcula pontos de campo distante (6x6 quad9 / 4x4 tri6)
        igp = 0
        do ie = 1, ne
            ncone            = model%elem_num_nodes(ie)
            el_r2_thresh(ie) = (3.5_dp**2) * elem_gauss(ie)%radius_sq
            far_start(ie)    = igp + 1

            do gp = 1, elem_gauss(ie)%n_gp
                igp = igp + 1
                wg  = elem_gauss(ie)%weight_jac(gp)

                gp_x(igp)  = elem_gauss(ie)%xg(1, gp)
                gp_y(igp)  = elem_gauss(ie)%xg(2, gp)
                gp_z(igp)  = elem_gauss(ie)%xg(3, gp)
                gp_nx(igp) = elem_gauss(ie)%normal(1, gp)
                gp_ny(igp) = elem_gauss(ie)%normal(2, gp)
                gp_nz(igp) = elem_gauss(ie)%normal(3, gp)

                ug  = 0.0_dp
                tg  = 0.0_dp
                thg = 0.0_dp
                qng = 0.0_dp
                do m = 1, ncone
                    ik     = model%elem_conn(m, ie)
                    ff_val = elem_gauss(ie)%shape_fn(m, gp)
                    ug     = ug  + ff_val * u_node(:, ik)
                    tg     = tg  + ff_val * t_elem(:, m, ie)
                    thg    = thg + ff_val * theta_node(ik)
                    qng    = qng + ff_val * qn_elem(m, ie)
                end do

                gp_u(:, igp) = ug  * wg
                gp_t(:, igp) = tg  * wg
                gp_th(igp)   = thg * wg
                gp_qn(igp)   = qng * wg
            end do
            far_end(ie) = igp
        end do

        ! 2. Pre-calcula pontos refinados de campo proximo (32x32) em paralelo
        do ie = 1, ne
            near_start(ie) = (ie - 1) * npg_near * npg_near + 1
            near_end(ie)   = ie * npg_near * npg_near
        end do

        !$omp parallel do default(none) &
        !$omp shared(ne, model, elem_gauss, u_node, theta_node, t_elem, qn_elem, &
        !$omp        near_start, x_gl_near, w_gl_near, &
        !$omp        fn_x, fn_y, fn_z, fn_nx, fn_ny, fn_nz, fn_u, fn_t, fn_th, fn_qn) &
        !$omp private(ie, ncone, i, j, igp, g1, g2, tri_jac, ff_loc, fd1_loc, fd2_loc, &
        !$omp         xg_fine, nrm_fine, jac_fine, wg, ug, tg, thg, qng, m, ik, ff_val) &
        !$omp schedule(static)
        do ie = 1, ne
            ncone = model%elem_num_nodes(ie)
            do i = 1, npg_near
                do j = 1, npg_near
                    igp = near_start(ie) + (i - 1) * npg_near + (j - 1)

                    if (ncone == 9) then
                        g1      = x_gl_near(i)
                        g2      = x_gl_near(j)
                        tri_jac = 1.0_dp
                    else
                        g1      = 0.5_dp  * (1.0_dp + x_gl_near(i))
                        g2      = 0.25_dp * (1.0_dp - x_gl_near(i)) * (1.0_dp + x_gl_near(j))
                        tri_jac = 0.125_dp * (1.0_dp - x_gl_near(i))
                    end if

                    call eval_shape_functions(ncone, g1, g2, ff_loc, fd1_loc, fd2_loc)
                    call surface_point_and_normal(ncone, elem_gauss(ie)%elem_xyz, &
                                                  ff_loc, fd1_loc, fd2_loc, &
                                                  xg_fine, nrm_fine, jac_fine)

                    ug  = 0.0_dp
                    tg  = 0.0_dp
                    thg = 0.0_dp
                    qng = 0.0_dp
                    do m = 1, ncone
                        ik     = model%elem_conn(m, ie)
                        ff_val = ff_loc(m)
                        ug     = ug  + ff_val * u_node(:, ik)
                        tg     = tg  + ff_val * t_elem(:, m, ie)
                        thg    = thg + ff_val * theta_node(ik)
                        qng    = qng + ff_val * qn_elem(m, ie)
                    end do

                    wg          = w_gl_near(i) * w_gl_near(j) * tri_jac * jac_fine
                    fn_x(igp)   = xg_fine(1)
                    fn_y(igp)   = xg_fine(2)
                    fn_z(igp)   = xg_fine(3)
                    fn_nx(igp)  = nrm_fine(1)
                    fn_ny(igp)  = nrm_fine(2)
                    fn_nz(igp)  = nrm_fine(3)
                    fn_u(:, igp) = ug  * wg
                    fn_t(:, igp) = tg  * wg
                    fn_th(igp)  = thg * wg
                    fn_qn(igp)  = qng * wg
                end do
            end do
        end do
        !$omp end parallel do

        ! 3. Avaliacao paralela das identidades integrais 3D em cada ponto interno
        !$omp parallel do default(none) &
        !$omp shared(nint, ne, model, elem_gauss, el_r2_thresh, far_start, far_end, &
        !$omp        near_start, near_end, gp_x, gp_y, gp_z, gp_nx, gp_ny, gp_nz, &
        !$omp        gp_u, gp_t, gp_th, gp_qn, fn_x, fn_y, fn_z, fn_nx, fn_ny, fn_nz, &
        !$omp        fn_u, fn_t, fn_th, fn_qn, u_int, theta_int, q_int, &
        !$omp        sigma_int, sigma_int_prin, sigma_int_vm) &
        !$omp private(ip, xi_x, xi_y, xi_z, ie, dist_c2, g_start, g_end, &
        !$omp         u_tmp, th_tmp, q_tmp, sig_tmp) &
        !$omp schedule(guided)
        do ip = 1, nint
            xi_x = model%internal_coords(1, ip)
            xi_y = model%internal_coords(2, ip)
            xi_z = model%internal_coords(3, ip)

            u_tmp   = 0.0_dp
            th_tmp  = 0.0_dp
            q_tmp   = 0.0_dp
            sig_tmp = 0.0_dp

            do ie = 1, ne
                dist_c2 = (xi_x - elem_gauss(ie)%centroid(1))**2 + &
                          (xi_y - elem_gauss(ie)%centroid(2))**2 + &
                          (xi_z - elem_gauss(ie)%centroid(3))**2
                if (dist_c2 > el_r2_thresh(ie)) then
                    g_start = far_start(ie)
                    g_end   = far_end(ie)
                    call accumulate_thermoelastic_range(g_start, g_end, &
                         gp_x, gp_y, gp_z, gp_nx, gp_ny, gp_nz, gp_u, gp_t, gp_th, gp_qn, &
                         xi_x, xi_y, xi_z, model, u_tmp, th_tmp, q_tmp, sig_tmp)
                else
                    g_start = near_start(ie)
                    g_end   = near_end(ie)
                    call accumulate_thermoelastic_range(g_start, g_end, &
                         fn_x, fn_y, fn_z, fn_nx, fn_ny, fn_nz, fn_u, fn_t, fn_th, fn_qn, &
                         xi_x, xi_y, xi_z, model, u_tmp, th_tmp, q_tmp, sig_tmp)
                end if
            end do

            ! Termo livre constitutivo de Duhamel-Neumann: -gamma_t * theta(xi) * delta_ij
            sig_tmp(1) = sig_tmp(1) - model%gamma_t * th_tmp
            sig_tmp(2) = sig_tmp(2) - model%gamma_t * th_tmp
            sig_tmp(3) = sig_tmp(3) - model%gamma_t * th_tmp

            u_int(:, ip)     = u_tmp
            theta_int(ip)    = th_tmp
            q_int(:, ip)     = q_tmp
            sigma_int(:, ip) = sig_tmp

            call calc_principal_and_vm(sigma_int(:, ip), sigma_int_prin(:, ip), sigma_int_vm(ip))
        end do
        !$omp end parallel do

        deallocate(el_r2_thresh, far_start, far_end, near_start, near_end)
        deallocate(gp_x, gp_y, gp_z, gp_nx, gp_ny, gp_nz, gp_u, gp_t, gp_th, gp_qn)
        deallocate(fn_x, fn_y, fn_z, fn_nx, fn_ny, fn_nz, fn_u, fn_t, fn_th, fn_qn)
    end subroutine compute_internal_points

end module bem_stress


! ==============================================================================
! MODULO: bem_io_and_postproc
!   Leitura do arquivo de entrada termoelastoestatico 3D (.dat), reconstrucao
!   dos campos completos no contorno e dominio, calculo de equilibrio global
!   (forcas, momentos e balanco termico) e gravacao do relatorio completo e
!   dos arquivos tabulares (bound_results.dat, stresses.dat, internal_points.dat).
! ==============================================================================
module bem_io_and_postproc
    use bem_constants, only: dp, stderr, NDOF_NODE, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t, init_material_constants
    use bem_stress,    only: compute_boundary_stresses, compute_internal_points
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Le o arquivo de entrada padrao 'thermostatic3d.dat' e faz eco estruturado
    ! no relatorio de saida 'saidaTermoEstatica3D.dat'.
    ! --------------------------------------------------------------------------
    subroutine read_input_file(unit_in, unit_out, model)
        integer,           intent(in)  :: unit_in, unit_out
        type(bem_model_t), intent(out) :: model

        integer :: i, ie, j, d, node_id, elem_id, bc_code, max_adj, ncone
        character(len=1), parameter :: dof_lbl(4) = ['X', 'Y', 'Z', 'T']

        write(unit_out, '(1X, 79("*"))')

        ! 1. Titulo do problema
        read(unit_in, '(A)') model%title
        write(unit_out, '(1X, A)') trim(model%title)

        ! 2. Dimensoes da malha e propriedades termoelasticas isotropicas 3D
        read(unit_in, *) model%n_nodes, model%n_elem, model%n_internal
        read(unit_in, *) model%rge, model%xnu, model%kt, model%alpha_t
        call init_material_constants(model)

        write(unit_out, 300) model%n_nodes, model%n_elem, model%n_internal, &
                             model%rge, model%young, model%xnu, model%xlame, &
                             model%kt, model%alpha_t, model%gamma_t, model%beta_t
    300 format(//' DATA'//2X, &
               'NUMBER OF BOUNDARY NODES    =', I6/2X, &
               'NUMBER OF BOUNDARY ELEMENTS =', I6/2X, &
               'NUMBER OF INTERNAL POINTS   =', I6/2X, &
               'SHEAR MODULUS (G = MU)      =', ES15.7/2X, &
               'YOUNG MODULUS (E)           =', ES15.7/2X, &
               'POISSON RATIO (NU)          =', F12.6/2X, &
               'LAME CONSTANT (LAMBDA)      =', ES15.7/2X, &
               'THERMAL CONDUCTIVITY (K_T)  =', ES15.7/2X, &
               'THERMAL EXPANSION (ALPHA_T) =', ES15.7/2X, &
               'THERMOELASTIC MOD (GAMMA_T) =', ES15.7/2X, &
               'RIZZO-SHIPPY FACTOR (BETA_T)=', ES15.7/)

        ! Alocacao dinamica sob medida
        allocate(model%node_coords(3, model%n_nodes))
        allocate(model%elem_num_nodes(model%n_elem))
        allocate(model%elem_conn(MAX_ELEM_NODES, model%n_elem))
        allocate(model%bc_type(NDOF_NODE, model%n_elem))
        allocate(model%bc_val(NDOF_NODE, MAX_ELEM_NODES, model%n_elem))
        allocate(model%node_elem_count(model%n_nodes))
        allocate(model%internal_coords(3, max(0, model%n_internal)))

        model%elem_conn = 0
        model%bc_type   = 0
        model%bc_val    = 0.0_dp

        ! 3. Coordenadas dos nos de contorno
        write(unit_out, '(//2X, "BOUNDARY NODES COORDINATES"///4X, &
                         &"NODE", 12X, "X", 18X, "Y", 18X, "Z"/)')
        do i = 1, model%n_nodes
            read(unit_in, *) node_id, model%node_coords(1, node_id), &
                                      model%node_coords(2, node_id), &
                                      model%node_coords(3, node_id)
        end do
        do i = 1, model%n_nodes
            write(unit_out, '(3X, I5, 3(4X, ES15.7))') i, model%node_coords(:, i)
        end do

        ! 4. Conectividades dos elementos (quad9 ou tri6)
        write(unit_out, '(//2X, "ELEMENT CONNECTIVITIES"///2X, &
                         &"ELEMENT", 1X, "NO.CON.", 24X, "NODES"/)')
        do i = 1, model%n_elem
            read(unit_in, *) elem_id, ncone, (model%elem_conn(j, elem_id), j = 1, ncone)
            if (ncone /= 9 .and. ncone /= 6) then
                write(stderr, '(A, I0, A, I0)') &
                    "ERRO: Elemento ", elem_id, " possui ncone nao suportado (use 6 ou 9): ", ncone
                error stop 1
            end if
            model%elem_num_nodes(elem_id) = ncone
            write(unit_out, '(3X, I5, 4X, I2, 2X, 9(2X, I5))') &
                elem_id, ncone, (model%elem_conn(j, elem_id), j = 1, ncone)
        end do

        ! 5. Condicoes de contorno por elemento (4 linhas por elemento: X, Y, Z, T)
        write(unit_out, '(//2X, "BOUNDARY CONDITIONS (0 = PRIMARY u/theta, ", &
                         &"1 = SECONDARY t/q_n)"//1X, &
                         &"ELEM", 2X, "DOF", 1X, "CODE", 24X, "PRESCRIBED VALUES"/)')
        do i = 1, model%n_elem
            do d = 1, NDOF_NODE
                read(unit_in, *) elem_id, bc_code, &
                                 (model%bc_val(d, j, elem_id), j = 1, model%elem_num_nodes(elem_id))
                model%bc_type(d, elem_id) = bc_code
            end do
            ncone = model%elem_num_nodes(elem_id)
            do d = 1, NDOF_NODE
                write(unit_out, '(1X, I5, 2X, A1, 3X, I2, 2X, 9(1X, G11.4))') &
                    elem_id, dof_lbl(d), model%bc_type(d, elem_id), &
                    (model%bc_val(d, j, elem_id), j = 1, ncone)
            end do
        end do

        ! 6. Coordenadas dos pontos internos
        if (model%n_internal > 0) then
            read(unit_in, *) ((model%internal_coords(j, i), j = 1, 3), i = 1, model%n_internal)
            write(unit_out, '(//2X, "INTERNAL POINTS COORDINATES"//4X, &
                             &"POINT", 11X, "X", 18X, "Y", 18X, "Z"/)')
            do i = 1, model%n_internal
                write(unit_out, '(3X, I5, 3(4X, ES15.7))') i, model%internal_coords(:, i)
            end do
        end if

        ! 7. Tabela dinamica de adjacencia no -> elementos
        model%node_elem_count = 0
        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
            end do
        end do

        max_adj = max(1, maxval(model%node_elem_count))
        allocate(model%node_elements(max_adj, model%n_nodes))
        model%node_elements   = 0
        model%node_elem_count = 0

        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
                model%node_elements(model%node_elem_count(node_id), node_id) = ie
            end do
        end do
    end subroutine read_input_file


    ! --------------------------------------------------------------------------
    ! Reconstroi os campos completos no contorno (u_node, theta_node, t_elem,
    ! qn_elem), calcula as tensoes no contorno (Traction-Recovery 3D) e avalia
    ! todos os campos nos pontos internos.
    ! --------------------------------------------------------------------------
    subroutine recover_fields_and_internal_points(model, elem_gauss, sol_vec, &
                                                  u_node, theta_node, t_elem, qn_elem, &
                                                  sigma_elem, sigma_node, sigma_principal, sigma_vm, &
                                                  u_int, theta_int, q_int, &
                                                  sigma_int, sigma_int_prin, sigma_int_vm)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(in)  :: sol_vec(:)
        real(dp),                intent(out) :: u_node(:,:)
        real(dp),                intent(out) :: theta_node(:)
        real(dp),                intent(out) :: t_elem(:,:,:)
        real(dp),                intent(out) :: qn_elem(:,:)
        real(dp),                intent(out) :: sigma_elem(:,:,:)
        real(dp),                intent(out) :: sigma_node(:,:)
        real(dp),                intent(out) :: sigma_principal(:,:)
        real(dp),                intent(out) :: sigma_vm(:)
        real(dp),                intent(out) :: u_int(:,:)
        real(dp),                intent(out) :: theta_int(:)
        real(dp),                intent(out) :: q_int(:,:)
        real(dp),                intent(out) :: sigma_int(:,:)
        real(dp),                intent(out) :: sigma_int_prin(:,:)
        real(dp),                intent(out) :: sigma_int_vm(:)

        integer :: j, ie, k, m, d, ncone, elem_j

        t_elem  = 0.0_dp
        qn_elem = 0.0_dp

        ! Inicializa primarias com o vetor solucao {x}
        do j = 1, model%n_nodes
            u_node(1, j)  = sol_vec(NDOF_NODE * (j - 1) + 1)
            u_node(2, j)  = sol_vec(NDOF_NODE * (j - 1) + 2)
            u_node(3, j)  = sol_vec(NDOF_NODE * (j - 1) + 3)
            theta_node(j) = sol_vec(NDOF_NODE * (j - 1) + 4)
        end do

        ! 1. Recupera tracoes t_elem(1:3, k, ie) e fluxos qn_elem(k, ie) desfazendo o escalonamento
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            do d = 1, 3
                if (model%bc_type(d, ie) == 0) then
                    do k = 1, ncone
                        j = model%elem_conn(k, ie)
                        t_elem(d, k, ie) = sol_vec(NDOF_NODE * (j - 1) + d) * model%rge
                    end do
                else
                    t_elem(d, 1:ncone, ie) = model%bc_val(d, 1:ncone, ie)
                end if
            end do

            if (model%bc_type(4, ie) == 0) then
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    qn_elem(k, ie) = sol_vec(NDOF_NODE * (j - 1) + 4) * model%kt
                end do
            else
                qn_elem(1:ncone, ie) = model%bc_val(4, 1:ncone, ie)
            end if
        end do

        ! 2. Restaura os valores prescritos das variaveis primarias nos nos com bc_type == 0
        do j = 1, model%n_nodes
            do d = 1, NDOF_NODE
                elem_loop: do k = 1, model%node_elem_count(j)
                    elem_j = model%node_elements(k, j)
                    if (model%bc_type(d, elem_j) == 0) then
                        do m = 1, model%elem_num_nodes(elem_j)
                            if (model%elem_conn(m, elem_j) == j) then
                                if (d <= 3) then
                                    u_node(d, j) = model%bc_val(d, m, elem_j)
                                else
                                    theta_node(j) = model%bc_val(4, m, elem_j)
                                end if
                                exit elem_loop
                            end if
                        end do
                    end if
                end do elem_loop
            end do
        end do

        ! 3. Tensoes termoelasticas no contorno (Traction-Recovery 3D)
        call compute_boundary_stresses(model, u_node, theta_node, t_elem, &
                                       sigma_elem, sigma_node, sigma_principal, sigma_vm)

        ! 4. Deslocamentos, temperaturas, fluxos e tensoes nos pontos internos
        if (model%n_internal > 0) then
            call compute_internal_points(model, elem_gauss, u_node, theta_node, t_elem, qn_elem, &
                                         u_int, theta_int, q_int, &
                                         sigma_int, sigma_int_prin, sigma_int_vm)
        end if
    end subroutine recover_fields_and_internal_points


    ! --------------------------------------------------------------------------
    ! Grava os resultados primarios e secundarios no relatorio completo
    ! (saidaTermoEstatica3D.dat), verifica o equilibrio global de forcas,
    ! momentos e balanco termico liquido, e exporta bound_results.dat.
    ! --------------------------------------------------------------------------
    subroutine write_results(unit_out, unit_bnd, model, elem_gauss, &
                             u_node, theta_node, t_elem, qn_elem)
        integer,                 intent(in) :: unit_out, unit_bnd
        type(bem_model_t),       intent(in) :: model
        type(elem_gauss_data_t), intent(in) :: elem_gauss(:)
        real(dp),                intent(in) :: u_node(:,:)
        real(dp),                intent(in) :: theta_node(:)
        real(dp),                intent(in) :: t_elem(:,:,:)
        real(dp),                intent(in) :: qn_elem(:,:)

        integer  :: i, ie, k, j, d, gp, ncone, n_adj
        integer  :: n_dir(NDOF_NODE), bc_code(NDOF_NODE)
        real(dp) :: sec_dir(NDOF_NODE), sec_all(NDOF_NODE), sec_exp(NDOF_NODE)
        real(dp) :: force_res(3), mom_res(3), q_net, area_tot
        real(dp) :: tg(3), qng, xg(3), wg, ff_val

        ! --- 1. Verificacao integral do equilibrio global e balanco termico ---
        force_res = 0.0_dp
        mom_res   = 0.0_dp
        q_net     = 0.0_dp
        area_tot  = 0.0_dp

        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            do gp = 1, elem_gauss(ie)%n_gp
                wg  = elem_gauss(ie)%weight_jac(gp)
                xg  = elem_gauss(ie)%xg(:, gp)
                tg  = 0.0_dp
                qng = 0.0_dp
                do k = 1, ncone
                    ff_val = elem_gauss(ie)%shape_fn(k, gp)
                    tg     = tg  + ff_val * t_elem(:, k, ie)
                    qng    = qng + ff_val * qn_elem(k, ie)
                end do
                area_tot     = area_tot + wg
                force_res    = force_res + tg * wg
                mom_res(1)   = mom_res(1) + (xg(2) * tg(3) - xg(3) * tg(2)) * wg
                mom_res(2)   = mom_res(2) + (xg(3) * tg(1) - xg(1) * tg(3)) * wg
                mom_res(3)   = mom_res(3) + (xg(1) * tg(2) - xg(2) * tg(1)) * wg
                q_net        = q_net + qng * wg
            end do
        end do

        ! --- 2. Relatorio detalhado (saidaTermoEstatica3D.dat) ---
        write(unit_out, '(/1X, 79("*")/)')
        write(unit_out, '(10X, "THERMOSTATIC3D - 3D LINEAR THERMOELASTOSTATIC RESULTS"/)')
        write(unit_out, '(1X, 79("*")/)')
        write(unit_out, '(2X, "GLOBAL INTEGRAL BALANCE VERIFICATION:")')
        write(unit_out, '(4X, "Total Boundary Area          =", ES16.8)') area_tot
        write(unit_out, '(4X, "Resultant Force (Fx, Fy, Fz) =", 3(1X, ES15.7))') force_res
        write(unit_out, '(4X, "Resultant Moment (Mx,My,Mz)  =", 3(1X, ES15.7))') mom_res
        write(unit_out, '(4X, "Net Thermal Flux int(q_n dG) =", ES16.8/)') q_net

        write(unit_out, '(2X, "BOUNDARY NODES - DISPLACEMENTS AND TEMPERATURE"// &
                         &2X, "NODE", 10X, "U_X", 15X, "U_Y", 15X, "U_Z", 14X, "THETA"/)')
        do i = 1, model%n_nodes
            write(unit_out, '(1X, I5, 4(2X, ES16.8))') i, u_node(:, i), theta_node(i)
        end do

        write(unit_out, '(//2X, "BOUNDARY ELEMENTS - TOTAL TRACTIONS AND NORMAL HEAT FLUX"// &
                         &1X, "ELEM", 3X, "NODE", 9X, "T_X", 15X, "T_Y", 15X, "T_Z", 14X, "Q_N"/)')
        do ie = 1, model%n_elem
            write(unit_out, '(1X, I5)') ie
            do k = 1, model%elem_num_nodes(ie)
                j = model%elem_conn(k, ie)
                write(unit_out, '(7X, I5, 4(2X, ES16.8))') j, t_elem(:, k, ie), qn_elem(k, ie)
            end do
        end do

        ! --- 3. Arquivo tabular de contorno (bound_results.dat) ---
        write(unit_bnd, '(A)') "# THERMOSTATIC3D - RESULTADOS DE CONTORNO (MEC 3D TERMOELASTOESTATICO)"
        write(unit_bnd, '(A, I0, A, I0, A, I0)') &
            "# NOS_CONTORNO = ", model%n_nodes, &
            "  ELEMENTOS = ", model%n_elem, &
            "  PONTOS_INTERNOS = ", model%n_internal
        write(unit_bnd, '(A)') "# Col  1     : NODE_ID"
        write(unit_bnd, '(A)') "# Col  2-4   : X, Y, Z"
        write(unit_bnd, '(A)') "# Col  5-8   : U_X, U_Y, U_Z, THETA"
        write(unit_bnd, '(A)') "# Col  9-12  : T_X, T_Y, T_Z, Q_N (media sobre faces Dirichlet se prescrito)"
        write(unit_bnd, '(A)') "# Col 13-16  : BC_X, BC_Y, BC_Z, BC_T (0 = primaria prescrita, 1 = secundaria)"

        do i = 1, model%n_nodes
            n_adj   = model%node_elem_count(i)
            n_dir   = 0
            sec_dir = 0.0_dp
            sec_all = 0.0_dp

            do j = 1, n_adj
                ie = model%node_elements(j, i)
                do k = 1, model%elem_num_nodes(ie)
                    if (model%elem_conn(k, ie) == i) then
                        do d = 1, 3
                            sec_all(d) = sec_all(d) + t_elem(d, k, ie)
                            if (model%bc_type(d, ie) == 0) then
                                n_dir(d)   = n_dir(d) + 1
                                sec_dir(d) = sec_dir(d) + t_elem(d, k, ie)
                            end if
                        end do
                        sec_all(4) = sec_all(4) + qn_elem(k, ie)
                        if (model%bc_type(4, ie) == 0) then
                            n_dir(4)   = n_dir(4) + 1
                            sec_dir(4) = sec_dir(4) + qn_elem(k, ie)
                        end if
                        exit
                    end if
                end do
            end do

            do d = 1, NDOF_NODE
                if (n_dir(d) > 0) then
                    bc_code(d) = 0
                    sec_exp(d) = sec_dir(d) / real(n_dir(d), dp)
                else
                    bc_code(d) = 1
                    sec_exp(d) = sec_all(d) / real(max(1, n_adj), dp)
                end if
            end do

            write(unit_bnd, '(I6, 3(1X, ES16.8), 8(1X, ES18.10), 4(1X, I2))') &
                i, model%node_coords(:, i), u_node(:, i), theta_node(i), sec_exp(:), bc_code(:)
        end do
    end subroutine write_results


    ! --------------------------------------------------------------------------
    ! Exporta as tensoes termoelasticas no contorno (Traction-Recovery 3D) para
    ! o relatorio principal e para o arquivo tabular stresses.dat.
    ! --------------------------------------------------------------------------
    subroutine output_boundary_stresses(unit_out, file_stress, model, theta_node, &
                                        sigma_elem, sigma_node, sigma_principal, sigma_vm)
        integer,           intent(in) :: unit_out
        character(len=*),  intent(in) :: file_stress
        type(bem_model_t), intent(in) :: model
        real(dp),          intent(in) :: theta_node(:)
        real(dp),          intent(in) :: sigma_elem(:,:,:)
        real(dp),          intent(in) :: sigma_node(:,:)
        real(dp),          intent(in) :: sigma_principal(:,:)
        real(dp),          intent(in) :: sigma_vm(:)

        integer :: i, ie, k, ik, unit_str

        write(unit_out, '(//1X, 79("*"))')
        write(unit_out, '(2X, "BOUNDARY NODES STRESSES (TRACTION-RECOVERY 3D - NODAL AVERAGED)")')
        write(unit_out, '(1X, 79("*"))')
        write(unit_out, '(1X, "NODE", 6X, "SIGMA_XX", 8X, "SIGMA_YY", 8X, "SIGMA_ZZ", 8X, &
                         &"SIGMA_XY", 8X, "SIGMA_YZ", 8X, "SIGMA_ZX", 7X, "VON_MISES", 9X, &
                         &"SIGMA_1", 9X, "SIGMA_2", 9X, "SIGMA_3"/)')
        do i = 1, model%n_nodes
            write(unit_out, '(1X, I5, 10(1X, ES15.7))') &
                i, sigma_node(:, i), sigma_vm(i), sigma_principal(:, i)
        end do

        write(unit_out, '(//1X, 79("*"))')
        write(unit_out, '(2X, "BOUNDARY ELEMENTS NODAL STRESSES")')
        write(unit_out, '(1X, 79("*"))')
        write(unit_out, '(1X, "ELEM", 3X, "NODE", 6X, "SIGMA_XX", 8X, "SIGMA_YY", 8X, &
                         &"SIGMA_ZZ", 8X, "SIGMA_XY", 8X, "SIGMA_YZ", 8X, "SIGMA_ZX"/)')
        do ie = 1, model%n_elem
            write(unit_out, '(1X, I5)') ie
            do k = 1, model%elem_num_nodes(ie)
                ik = model%elem_conn(k, ie)
                write(unit_out, '(8X, I5, 6(1X, ES15.7))') ik, sigma_elem(:, k, ie)
            end do
        end do

        open(newunit=unit_str, file=trim(file_stress), status='replace', action='write')
        write(unit_str, '(A)') "# THERMOSTATIC3D - BOUNDARY NODES STRESSES (TRACTION-RECOVERY 3D)"
        write(unit_str, '(A)') "# Col  1     : Node ID"
        write(unit_str, '(A)') "# Col  2-4   : X, Y, Z"
        write(unit_str, '(A)') "# Col  5-10  : Sigma_xx, Sigma_yy, Sigma_zz, Sigma_xy, Sigma_yz, Sigma_zx"
        write(unit_str, '(A)') "# Col 11     : Von Mises Equivalent Stress"
        write(unit_str, '(A)') "# Col 12-14  : Principal Stresses (Sigma_1 >= Sigma_2 >= Sigma_3)"
        write(unit_str, '(A)') "# Col 15     : Nodal Temperature Theta"
        do i = 1, model%n_nodes
            write(unit_str, '(I6, 3(1X, ES16.8), 11(1X, ES16.8))') &
                i, model%node_coords(:, i), sigma_node(:, i), sigma_vm(i), &
                sigma_principal(:, i), theta_node(i)
        end do
        close(unit_str)
    end subroutine output_boundary_stresses


    ! --------------------------------------------------------------------------
    ! Exporta deslocamentos, temperatura, fluxos de calor e tensoes nos pontos
    ! internos para o relatorio principal e para internal_points.dat.
    ! --------------------------------------------------------------------------
    subroutine output_internal_points(unit_out, file_int, model, u_int, theta_int, q_int, &
                                      sigma_int, sigma_int_prin, sigma_int_vm)
        integer,           intent(in) :: unit_out
        character(len=*),  intent(in) :: file_int
        type(bem_model_t), intent(in) :: model
        real(dp),          intent(in) :: u_int(:,:)
        real(dp),          intent(in) :: theta_int(:)
        real(dp),          intent(in) :: q_int(:,:)
        real(dp),          intent(in) :: sigma_int(:,:)
        real(dp),          intent(in) :: sigma_int_prin(:,:)
        real(dp),          intent(in) :: sigma_int_vm(:)

        integer :: ip, unit_int

        open(newunit=unit_int, file=trim(file_int), status='replace', action='write')
        write(unit_int, '(A)') "# THERMOSTATIC3D - INTERNAL POINTS DISPLACEMENTS, TEMPERATURE, FLUX AND STRESSES"
        write(unit_int, '(A, I0)') "# Total Internal Points: ", model%n_internal
        write(unit_int, '(A)') "# Col  1     : Point ID"
        write(unit_int, '(A)') "# Col  2-4   : X, Y, Z"
        write(unit_int, '(A)') "# Col  5-7   : U_X, U_Y, U_Z"
        write(unit_int, '(A)') "# Col  8     : THETA"
        write(unit_int, '(A)') "# Col  9-11  : Q_X, Q_Y, Q_Z"
        write(unit_int, '(A)') "# Col 12-17  : Sigma_xx, Sigma_yy, Sigma_zz, Sigma_xy, Sigma_yz, Sigma_zx"
        write(unit_int, '(A)') "# Col 18     : Von Mises Equivalent Stress"
        write(unit_int, '(A)') "# Col 19-21  : Principal Stresses (Sigma_1 >= Sigma_2 >= Sigma_3)"

        if (model%n_internal <= 0) then
            close(unit_int)
            return
        end if

        write(unit_out, '(//1X, 79("*"))')
        write(unit_out, '(2X, "INTERNAL POINTS - DISPLACEMENTS, TEMPERATURE AND HEAT FLUX")')
        write(unit_out, '(1X, 79("*"))')
        write(unit_out, '(1X, "PT", 8X, "U_X", 13X, "U_Y", 13X, "U_Z", 12X, "THETA", 12X, &
                         &"Q_X", 13X, "Q_Y", 13X, "Q_Z"/)')
        do ip = 1, model%n_internal
            write(unit_out, '(1X, I4, 7(1X, ES15.7))') ip, u_int(:, ip), theta_int(ip), q_int(:, ip)
        end do

        write(unit_out, '(//1X, 79("*"))')
        write(unit_out, '(2X, "INTERNAL POINTS - THERMOELASTIC STRESSES")')
        write(unit_out, '(1X, 79("*"))')
        write(unit_out, '(1X, "PT", 6X, "SIGMA_XX", 8X, "SIGMA_YY", 8X, "SIGMA_ZZ", 8X, &
                         &"SIGMA_XY", 8X, "SIGMA_YZ", 8X, "SIGMA_ZX", 7X, "VON_MISES", 9X, &
                         &"SIGMA_1", 9X, "SIGMA_2", 9X, "SIGMA_3"/)')
        do ip = 1, model%n_internal
            write(unit_out, '(1X, I4, 10(1X, ES15.7))') &
                ip, sigma_int(:, ip), sigma_int_vm(ip), sigma_int_prin(:, ip)
            write(unit_int, '(I6, 20(1X, ES16.8))') &
                ip, model%internal_coords(:, ip), u_int(:, ip), theta_int(ip), q_int(:, ip), &
                sigma_int(:, ip), sigma_int_vm(ip), sigma_int_prin(:, ip)
        end do

        write(unit_out, '(/1X, 79("*"))')
        close(unit_int)
    end subroutine output_internal_points

end module bem_io_and_postproc


! ==============================================================================
! PROGRAMA PRINCIPAL: thermostatic3d
!   Orquestra o fluxo completo do solver MEC 3D de Termoelastoestatica Linear:
!     BEGIN -> INPUT -> PRECOMPUTE -> GHMAT -> APPLY_BC -> SOLVER ->
!     RECOVER + TRACTION-RECOVERY + INTERNAL -> OUTPUT -> END
! ==============================================================================
program thermostatic3d
    use bem_constants,       only: dp, NDOF_NODE, MAX_ELEM_NODES
    use bem_types,           only: bem_model_t, elem_gauss_data_t, free_bem_model
    use bem_geometry,        only: precompute_elements_gauss
    use bem_assembly,        only: assemble_hg_matrices, apply_boundary_conditions
    use bem_solver,          only: solve_thermoelastic_system_3d
    use bem_io_and_postproc, only: read_input_file, recover_fields_and_internal_points, &
                                   write_results, output_boundary_stresses, output_internal_points
    !$ use omp_lib,          only: omp_get_max_threads, omp_get_wtime
    implicit none

    character(len=256) :: file_in, file_out, file_bnd, file_str, file_int
    integer            :: unit_in, unit_out, unit_bnd, n_args, n_threads, ndof, n_int_alloc
    integer            :: clock_start, clock_end, clock_rate
    real(dp)           :: elapsed_sec
    !$ real(dp)        :: t_omp_start

    type(bem_model_t)                    :: model
    type(elem_gauss_data_t), allocatable :: elem_gauss(:)

    ! Matrizes globais do MEC e vetores de estado
    real(dp), allocatable :: H_mat(:,:)
    real(dp), allocatable :: G_mat(:,:,:)
    real(dp), allocatable :: A_mat(:,:)
    real(dp), allocatable :: rhs_sol(:)

    ! Campos completos de contorno
    real(dp), allocatable :: u_node(:,:), theta_node(:)
    real(dp), allocatable :: t_elem(:,:,:), qn_elem(:,:)
    real(dp), allocatable :: sigma_elem(:,:,:), sigma_node(:,:), sigma_principal(:,:), sigma_vm(:)

    ! Campos completos nos pontos internos
    real(dp), allocatable :: u_int(:,:), theta_int(:), q_int(:,:)
    real(dp), allocatable :: sigma_int(:,:), sigma_int_prin(:,:), sigma_int_vm(:)

    ! Arquivos padrao (podem ser sobrescritos via linha de comando)
    file_in  = "thermostatic3d.dat"
    file_out = "saidaTermoEstatica3D.dat"
    file_bnd = "bound_results.dat"
    file_str = "stresses.dat"
    file_int = "internal_points.dat"

    n_args = command_argument_count()
    if (n_args >= 1) call get_command_argument(1, file_in)
    if (n_args >= 2) call get_command_argument(2, file_out)
    if (n_args >= 3) call get_command_argument(3, file_bnd)
    if (n_args >= 4) call get_command_argument(4, file_str)
    if (n_args >= 5) call get_command_argument(5, file_int)

    n_threads = 1
    !$ n_threads = omp_get_max_threads()

    call system_clock(clock_start, clock_rate)
    !$ t_omp_start = omp_get_wtime()

    write(*, '(A)')     " ===================================================================="
    write(*, '(A)')     "  THERMOSTATIC3D - MEC 3D Termoelastoestatico (Fortran 2008 + OpenMP)"
    write(*, '(A)')     "  Elementos Quadraticos (quad9/tri6) - Rizzo & Shippy 3D + LAPACK"
    write(*, '(A, A)')  "  Arquivo de entrada     : ", trim(file_in)
    write(*, '(A, A)')  "  Relatorio completo     : ", trim(file_out)
    write(*, '(A, A)')  "  Contorno tabular       : ", trim(file_bnd)
    write(*, '(A, A)')  "  Tensoes no contorno    : ", trim(file_str)
    write(*, '(A, A)')  "  Pontos internos        : ", trim(file_int)
    write(*, '(A, I0)') "  Threads OpenMP ativas  : ", n_threads
    write(*, '(A)')     " ===================================================================="

    open(newunit=unit_in,  file=trim(file_in),  status="old",     action="read")
    open(newunit=unit_out, file=trim(file_out), status="replace", action="write")
    open(newunit=unit_bnd, file=trim(file_bnd), status="replace", action="write")

    ! 1. Leitura dos dados da malha, propriedades, CCs e pontos internos
    call read_input_file(unit_in, unit_out, model)
    ndof        = NDOF_NODE * model%n_nodes
    n_int_alloc = max(1, model%n_internal)

    write(*, '(A, I0, A, I0, A, I0, A, I0, A)') &
        "  -> Malha lida: ", model%n_nodes, " nos, ", model%n_elem, &
        " elementos, ", model%n_internal, " pontos internos (", ndof, " GDL)."

    ! Alocacao dinamica sob medida
    allocate(elem_gauss(model%n_elem))
    allocate(H_mat(ndof, ndof))
    allocate(G_mat(ndof, NDOF_NODE * MAX_ELEM_NODES, model%n_elem))
    allocate(A_mat(ndof, ndof))
    allocate(rhs_sol(ndof))

    allocate(u_node(3, model%n_nodes), theta_node(model%n_nodes))
    allocate(t_elem(3, MAX_ELEM_NODES, model%n_elem), qn_elem(MAX_ELEM_NODES, model%n_elem))
    allocate(sigma_elem(6, MAX_ELEM_NODES, model%n_elem))
    allocate(sigma_node(6, model%n_nodes), sigma_principal(3, model%n_nodes), sigma_vm(model%n_nodes))

    allocate(u_int(3, n_int_alloc), theta_int(n_int_alloc), q_int(3, n_int_alloc))
    allocate(sigma_int(6, n_int_alloc), sigma_int_prin(3, n_int_alloc), sigma_int_vm(n_int_alloc))

    ! 2. Pre-calculo geometrico nos pontos de Gauss e montagem de [H] e [G]
    write(*, '(A)') "  -> Pre-calculando geometria e montando matrizes [H] e [G] (OpenMP)..."
    call precompute_elements_gauss(model, elem_gauss)
    call assemble_hg_matrices(model, elem_gauss, H_mat, G_mat)

    ! 3. Aplicacao das condicoes de contorno e resolucao via LAPACK DGESV
    write(*, '(A)') "  -> Aplicando CCs e resolvendo sistema acoplado [A]{x} = {b} (DGESV)..."
    call apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs_sol)
    call solve_thermoelastic_system_3d(model, elem_gauss, A_mat, rhs_sol)

    ! 4. Reconstrucao dos campos de contorno, Traction-Recovery 3D e pontos internos
    write(*, '(A)') "  -> Recuperando tensoes no contorno (Traction-Recovery) e pontos internos..."
    call recover_fields_and_internal_points(model, elem_gauss, rhs_sol, &
                                            u_node, theta_node, t_elem, qn_elem, &
                                            sigma_elem, sigma_node, sigma_principal, sigma_vm, &
                                            u_int, theta_int, q_int, &
                                            sigma_int, sigma_int_prin, sigma_int_vm)

    ! 5. Exportacao do relatorio completo e dos arquivos tabulares
    call write_results(unit_out, unit_bnd, model, elem_gauss, &
                       u_node, theta_node, t_elem, qn_elem)
    call output_boundary_stresses(unit_out, file_str, model, theta_node, &
                                  sigma_elem, sigma_node, sigma_principal, sigma_vm)
    call output_internal_points(unit_out, file_int, model, u_int, theta_int, q_int, &
                                sigma_int, sigma_int_prin, sigma_int_vm)

    close(unit_in)
    close(unit_out)
    close(unit_bnd)

    deallocate(elem_gauss, H_mat, G_mat, A_mat, rhs_sol)
    deallocate(u_node, theta_node, t_elem, qn_elem)
    deallocate(sigma_elem, sigma_node, sigma_principal, sigma_vm)
    deallocate(u_int, theta_int, q_int, sigma_int, sigma_int_prin, sigma_int_vm)
    call free_bem_model(model)

    call system_clock(clock_end)
    elapsed_sec = real(clock_end - clock_start, dp) / real(max(1, clock_rate), dp)
    !$ elapsed_sec = omp_get_wtime() - t_omp_start

    write(*, '(A, F10.4, A)') "  Concluido com sucesso em ", elapsed_sec, " s."

end program thermostatic3d
