// Bigger square points
Point(1) = { -0.50,  -2.00,   0.00, 0.4};
Point(2) = { 0.50,  -2.00,   0.00, 0.4};
Point(3) = { 0.50,  2.00,   0.00, 0.4};
Point(4) = { -0.50,  2.00,   0.00, 0.4};

// Refinement region points
//Point(5) = { 1.00, -0.25,   0.00, 0.4};
//Point(6) = { 1.00,  0.25,   0.00, 0.4};
//Point(7) = {-1.00,  0.25,   0.00, 0.4};
//Point(8) = {-1.00, -0.25,   0.00, 0.4};

// Lines of the square
Line(1)  = {1, 2};
Line(2)  = {2, 3};
Line(3)  = {3, 4};
Line(4)  = {4, 1};

// Two central lines for mesh generation purposes
//Line(9)  = {5, 8};
//Line(10) = {6, 7};

//Line Loops to create physical surfaces
Line Loop(1)        = {1, 2, 3, 4};
Plane Surface(1)    = {1};
Physical Surface(1) = {1};

//Line Loop(2)        = {-9, 3, 10, 7};
//Plane Surface(2)    = {2};
//Physical Surface(2) = {2};

//Line Loop(3)        = {-10, 4, 5, 6};
//Plane Surface(3)    = {3};
//Physical Surface(3) = {3};

// Making a structured mesh in the central region
//Transfinite Line {7, -3} = 5 Using Progression 1;
//Transfinite Surface{2};
//Recombine Surface{2};

// Making a structured mesh in the other two regions
Transfinite Line {1, -3} = 64;
Transfinite Line {2, -4} = 256;
Transfinite Surface{1};
Recombine Surface{1};

//Transfinite Line {4, -6} = 5 Using Progression 1.25;
//Transfinite Surface{3};
//Recombine Surface{3};

// Defining physical lines for applying the boundary
// conditions
Physical Line(100) = {1};
Physical Line(200) = {2};
Physical Line(300) = {3};
Physical Line(400) = {4};
