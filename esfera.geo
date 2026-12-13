// ==============================================================================
// GEOMETRIA 3D: Oitante simetrico de uma esfera espessa vazada (a <= r <= b,
// x >= 0, y >= 0, z >= 0) para o solver THERMOSTATIC3D (MEC / BEM 3D).
//
// Superficies fisicas (Physical Surfaces):
//   - "inner" : casca esferica interna (r = a = 1.0 m) -> elementos tri6
//   - "outer" : casca esferica externa (r = b = 2.0 m) -> elementos tri6
//   - "sym_x" : plano de simetria x = 0                -> elementos quad9
//   - "sym_y" : plano de simetria y = 0                -> elementos quad9
//   - "sym_z" : plano de simetria z = 0                -> elementos quad9
//
// Malha mista conforme exercitando simultaneamente triangulos quadraticos curvos
// (tri6) nas superficies esfericas (sem polos degenerados, pois o oitante e um
// triangulo esferico equilatero 90-90-90 graus) e quadrilateros biquadraticos
// Lagrangeanos (quad9) com refinamento radial suave nos planos de simetria.
// ==============================================================================

SetFactory("OpenCASCADE");

a = 1.0;        // Raio interno da cavidade esferica [m]
b = 2.0;        // Raio externo da esfera espessa [m]
n_arc = 5;      // Divisoes ao longo de cada arco de 90 graus
n_rad = 6;      // Divisoes ao longo da espessura radial (b - a)

// 1. Construcao booleana exata do oitante da casca esferica
Sphere(1) = {0, 0, 0, b};
Sphere(2) = {0, 0, 0, a};
Box(3)    = {0, 0, 0, 2.0*b, 2.0*b, 2.0*b};

shell_full() = BooleanDifference{ Volume{1}; Delete; }{ Volume{2}; Delete; };
octant()     = BooleanIntersection{ Volume{shell_full(0)}; Delete; }{ Volume{3}; Delete; };

// 2. Identificacao robusta das 5 superficies fisicas via caixas envolventes
eps = 1.0e-4;
s_sym_x() = Surface In BoundingBox{-eps, -eps, -eps,  eps, b+eps, b+eps};
s_sym_y() = Surface In BoundingBox{-eps, -eps, -eps, b+eps,  eps, b+eps};
s_sym_z() = Surface In BoundingBox{-eps, -eps, -eps, b+eps, b+eps,  eps};

all_s()     = Boundary{ Volume{octant(0)}; };
s_in_cand() = Surface In BoundingBox{-eps, -eps, -eps, a+eps, a+eps, a+eps};
s_inner()   = s_in_cand();
s_inner()  -= s_sym_x();
s_inner()  -= s_sym_y();
s_inner()  -= s_sym_z();

s_outer()   = all_s();
s_outer()  -= s_sym_x();
s_outer()  -= s_sym_y();
s_outer()  -= s_sym_z();
s_outer()  -= s_inner();

Physical Surface("inner", 1) = {s_inner(0)};
Physical Surface("outer", 2) = {s_outer(0)};
Physical Surface("sym_x", 3) = {s_sym_x(0)};
Physical Surface("sym_y", 4) = {s_sym_y(0)};
Physical Surface("sym_z", 5) = {s_sym_z(0)};

// 3. Discretizacao estruturada das arestas (arcos esfericos + segmentos radiais)
c_inner() = Abs(Boundary{ Surface{s_inner(0)}; });
c_outer() = Abs(Boundary{ Surface{s_outer(0)}; });
c_rad_x() = Curve In BoundingBox{a-eps, -eps, -eps, b+eps,  eps,  eps};
c_rad_y() = Curve In BoundingBox{-eps, a-eps, -eps,  eps, b+eps,  eps};
c_rad_z() = Curve In BoundingBox{-eps, -eps, a-eps,  eps,  eps, b+eps};

Transfinite Curve {c_inner()} = n_arc + 1;
Transfinite Curve {c_outer()} = n_arc + 1;
// Progressao geometrica (> 1) concentra elementos proximo a r = a (onde d^3u/dr^3 ~ r^-5 e maior)
Transfinite Curve {c_rad_x(), c_rad_y(), c_rad_z()} = n_rad + 1 Using Progression 1.28;

// Planos de simetria (4 lados) -> malha estruturada de quadrilateros quad9
Transfinite Surface {s_sym_x(0), s_sym_y(0), s_sym_z(0)};
Recombine Surface   {s_sym_x(0), s_sym_y(0), s_sym_z(0)};

// Superficies esfericas (3 arcos de 90 graus) -> triangulos quadraticos tri6
Mesh.CharacteristicLengthMin = (Pi * a / 2.0) / (n_arc * 1.35);
Mesh.CharacteristicLengthMax = (Pi * b / 2.0) / (n_arc * 0.90);
Mesh.Algorithm = 6;              // Frontal-Delaunay para triangulos de alta qualidade
Mesh.ElementOrder = 2;           // Elementos isoparametricos quadraticos (2a ordem)
Mesh.SecondOrderLinear = 0;      // Projeta nos medios/centrais sobre a esfera exata
Mesh.HighOrderOptimize = 2;      // Otimiza qualidade dos elementos curvos de 2a ordem
