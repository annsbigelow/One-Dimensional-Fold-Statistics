#include <cstring>
#include <iostream>
#include <fstream>
#include <algorithm>

#include "mesh.hh"
#include "../crumple/vec3.hh"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCholesky>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <sys/types.h> // For checking the kernel of K
#include <sys/stat.h> // For checking the kernel of K

// TODO - update output routines to print the smooth Argyris triangles

/** The constructor reads in a mesh from a file, and sets up the vertices and
 * edge tables.
 * \param[in] mp a mesh_param structure containing simulation constants.
 * \param[in] filename the file to read from. */
mesh::mesh(mesh_param &mp,const char* filename) : mesh_param(mp),
    n_ep(0), eo(NULL), eom(NULL), to(NULL), tom(NULL), C_glob(NULL),
    normals(NULL), quadrature(false), odir(NULL) {
    FILE *fp=safe_fopen(filename,"rb");
    read_topology(fp);
    read_positions(fp);
    fclose(fp);
}

/** The constructor reads in mesh topology and vertex positions from separate
 * files.
 * \param[in] mp a mesh_param structure containing simulation constants.
 * \param[in] f_topo the file to read the mesh topology from.
 * \param[in] f_pts the file to read the vertex positions from. */
mesh::mesh(mesh_param &mp,const char* f_topo,const char* f_pts) :
    mesh_param(mp), n_ep(0), eo(NULL), eom(NULL), to(NULL), tom(NULL),
    C_glob(NULL), normals(NULL), quadrature(false), odir(NULL) {

    // Read in the mesh topology
    FILE *fp=safe_fopen(f_topo,"rb");
    read_topology(fp);
    fclose(fp);

    // Read in the vertex positions
    fp=safe_fopen(f_pts,"rb");
	read_positions(fp);
    fclose(fp);
}

/** The class destructor frees the dynamically allocated memory. The arrays
 * built by setup_springs() are NULL if it never ran (e.g. in unpack), and
 * deleting NULL is a no-op. */
mesh::~mesh() {
    if(odir!=NULL) delete [] odir;
    delete [] tom; delete [] to;
    delete [] eom; delete [] eo;
    delete [] edm;delete [] ed;
    delete [] ncn;
    delete [] xyz;
    delete [] pts;

	// FEM terms
	delete[] normals; delete[] C_glob;
}

/** Sets up the spring network table and builds FEM matrices. */
void mesh::setup_springs() {
    // Scan the triangle table, and store an edge (i,j) if i<j to ensure that
    // only one copy of each is kept
    eo=new int*[n+1];
    eom=new int[ns];
    int i,*eop=eom,*edp=edm;       
    for(i=0;i<n;i++) {
        eo[i]=eop;
        while(edp<ed[i+1]) {
            if(*edp>i) *(eop++)=*edp;
            edp++;
        }
    }
    eo[n]=eop;

    // Compute the number of triangles
    ntri=0;
    for(i=0;i<n;i++)
        ntri+=(ncn[i]&bflag)==0?ncn[i]:ncn[i]-1;
    if(ntri%3!=0) {
        fputs("Triangle count should be divisible by 3",stderr);
        exit(1);
    }
    ntri/=3;

    // Compute the triangle table
    to=new int*[n+1];
    tom=new int[5*ntri];
    int *top=tom;edp=edm;
    for(i=0;i<n;i++) {
        to[i]=top;

        // Enumerate triangles between successive edge pairs
        while(edp+1<ed[i+1]) {
            if(*edp>i&&edp[1]>i) {
                *(top++)=*edp;
                *(top++)=edp[1];
                *(top++)=edge_lookup(i,*edp);
                *(top++)=edge_lookup(*edp,edp[1]);
				*(top++)=edge_lookup(edp[1],i);
            }
            edp++;
        }

        // If this isn't a boundary case, then enumerate an
        // additional triangle
        if((ncn[i]&bflag)==0) {
            if(*edp>i && *ed[i]>i) {
                *(top++)=*edp;
                *(top++)=*ed[i];
                *(top++)=edge_lookup(i,*edp);
				*(top++)=edge_lookup(*edp,*ed[i]);
				*(top++)=edge_lookup(*ed[i],i);
            }
        }
        edp++;
    }
	to[n]=top;

	normals = new double[2*ns];
	C_glob = new double[ntri*441];
}

void mesh::setup_fem() {
	// Define the global normal directions
	global_normals();
	// Build change of bases matrices
	buildC();
	// Mark the DOFs fixed by the boundary conditions
	setup_boundary();
}

/** Marks the DOFs fixed by the clamped boundary conditions, storing them in
 * bnd_mask and bnd_dofs. Nothing is marked if fix_boundary is false.
 *
 * A boundary edge is an edge that belongs to exactly one triangle. On a
 * boundary edge parallel to the y-axis, all vertex DOFs except w_xx are
 * clamped; on one parallel to the x-axis, all except w_yy. The edge's
 * normal-derivative DOF is always clamped.
 *
 * NOTE: this rule assumes that every boundary edge is parallel to the x- or
 * y-axis, as on the rectangular rec48 meshes. For a boundary edge that is
 * neither, only its normal-derivative DOF is clamped and its vertex DOFs are
 * left free. Clamping such an edge correctly requires expressing the vertex
 * derivative DOFs in the edge's tangential/normal frame. */
void mesh::setup_boundary() {
	bnd_mask.assign(Adof2,0);
	bnd_dofs.clear();
	if(!fix_boundary) return;

	// Count the number of triangles that each edge belongs to
	std::vector<int> tri_count(ns,0);
	for(int *top=tom;top<tom+5*ntri;top+=5)
		for(int k=2;k<5;k++) tri_count[top[k]]++;

	// Mark the DOFs on each boundary edge
	const double tol=1e-12;
	for(int i=0;i<n;i++) for(int *eop=eo[i];eop<eo[i+1];eop++) {
		int l=int(eop-eom);
		if(tri_count[l]!=1) continue;
		int j=*eop;
		double dx=xyz[3*j]-xyz[3*i], dy=xyz[3*j+1]-xyz[3*i+1];
		if(std::abs(dx)<tol) { // Parallel to the y-axis: leave w_xx free
			for(int k=0;k<6;k++) if(k!=3) bnd_mask[6*i+k]=bnd_mask[6*j+k]=1;
		}
		else if(std::abs(dy)<tol) { // Parallel to the x-axis: leave w_yy free
			for(int k=0;k<5;k++) bnd_mask[6*i+k]=bnd_mask[6*j+k]=1;
		}
		bnd_mask[6*n+l]=1;
	}

	// Store the list of clamped DOFs
	for(int k=0;k<Adof2;k++) if(bnd_mask[k]) bnd_dofs.push_back(k);
}

void mesh::build_matrices() {
	M_sp.resize(Adof2,Adof2); K_sp.resize(Adof2, Adof2);
	M_sp.setZero(); K_sp.setZero();
	if (quadrature)
		setup_quad_matrices();
	else
		setup_fem_matrices();
}

int mesh::edge_lookup(int i,int j) {
    if(i>j) {int k=j;j=i;i=k;}
    for(int *eop=eo[i];eop<eo[i+1];eop++) {
        if(*eop==j) return int(eop-eom);
    }
    fputs("Can't find edge index\n",stderr);
    exit(1);
}

/** Build the FEM mass and stiffness matrices. */
void mesh::setup_fem_matrices() {
	// Build the mass matrix and global stiffness matrix
	assemble_M();
	assemble_K();

	if(!implicit) {
		// Enforce essential/Dirichlet boundary conditions
		set_zero_DOF(M_sp);
		Asolver.analyzePattern(M_sp);
		Asolver.factorize(M_sp);
		if (Asolver.info()!=Eigen::Success) {
			printf("Mass matrix factorization failed\n");
			exit(1);
		}
		printf("Mass matrix factorized successfully.\n");
	}

	//stability_diagnostic();
}


/** Assembles the mass matrix using pre-computed integral values. */
void mesh::assemble_M() {
	typedef Eigen::Triplet<double> T; // Use a list of triplets for fast computation
	std::vector<T> triplets;
	triplets.reserve(6*Adof2); // Get (estimated) memory up front for performance

	int *top=tom, tri=0, argv[21];
	double vb[6], l[3], na[6];
	for(int Ti=0;Ti<n;Ti++) { // Loop through generating indices
		while(top<to[Ti+1]) { // Loop through triangles
			// Get coordinates from reference domain
			int v[3]={Ti,*top,top[1]};
			int ed[3]={top[2],top[4],top[3]}; // Edges 1,2,3
			tri_geo(v,vb,l,na);

			// Reference map Jacobian
			double detF=vb[0]*vb[3]-vb[2]*vb[1];
			double mass = detF*rho;
			
			// Check the local normal direction against global
			float signs[21];
			for (int i=0;i<18;i++) signs[i]=1;
			for (int i=0;i<3;i++) {
				signs[18+i] = na[2*i]*normals[2*ed[i]]+na[2*i+1]*normals[2*ed[i]+1];
			}

			get_argv(argv,v,ed);
	
			for (int I=0;I<21;I++)
			for (int J=0;J<21;J++) {
				double sum=0.;
				for (int a=0;a<21;a++)
				for (int b=0;b<21;b++) {
					sum += signs[I]*signs[J]*C_glob[441*tri+21*a+I]*C_glob[441*tri+21*b+J]*S[21*a+b];
				}
				triplets.push_back(Eigen::Triplet<double>(argv[I],argv[J],mass*sum));
			}

			top+=5; tri+=1;
		}
	}

	// Convert triplets list to SparseMatrix.
	// Contributions in same row,col are summed automatically.
	M_sp.setFromTriplets(triplets.begin(),triplets.end());
	printf("Assembled M.\n");
}

/** Sets boundary conditions in the matrix involved in the time-integration linear solve. */
// TODO : Add the capability to check the scale of entries in the matrix to determine the 
//		the appropriate diagonal element in a boundary row/column.
void mesh::set_zero_DOF(Eigen::SparseMatrix<double, Eigen::RowMajor> &Mat) {
	if(static_cast<int>(bnd_mask.size())!=Adof2) {
		fputs("Boundary DOFs not set up: call setup_fem() first\n",stderr);
		exit(1);
	}

	// Zero out the boundary rows/cols of Mat. Take advantage of Eigen's sparse structure.
	for(int i=0;i<Mat.outerSize();++i) {
		// Iterate through nonzero entries
		for(Eigen::SparseMatrix<double,Eigen::RowMajor>::InnerIterator it(Mat,i);
				it; ++it) {
			if (bnd_mask[it.row()] || bnd_mask[it.col()])
				it.valueRef() = 0.0;
		}
	}
	// Set diagonal elements to 1
	for(int k : bnd_dofs) Mat.coeffRef(k,k)=1.0;
	// Remove zeros to avoid skewing sparse density calculation
	Mat.prune(0.0);

	printf("Set boundary conditions.\n");
}

/** Assembles the stiffness matrix from the biharmonic term in the FEM computations. */
void mesh::assemble_K() {
	typedef Eigen::Triplet<double> T;
	std::vector<T> triplets;
	// Get (estimated) memory up front for performance
	triplets.reserve(6*Adof2);

	int *top=tom, tri=0, argv[21];
	double vb[6],l[3],na[6];
	for (int Ti=0;Ti<n;Ti++)
		while (top<to[Ti+1]) {
			int v[3]={ Ti,*top,top[1] };
			int ed[3]={ top[2],top[4],top[3] };
			tri_geo(v,vb,l,na);
			double B[4]={ vb[0],vb[2],vb[1],vb[3] };
			double detF = vb[0]*vb[3] - vb[2]*vb[1];
			double fac = 1/(detF*detF);
			double prefac = kappa*detF;
			if (detF <= 1e-13) {
				printf("Error: detF=%g < 0. Triangle %d.\n",detF,tri);
				exit(1);
			}

			get_argv(argv,v,ed);

			float signs[21];
			for (int i=0;i<18;i++) signs[i]=1;
			for (int i=0;i<3;i++)
				signs[18+i] = na[2*i]*normals[2*ed[i]]+na[2*i+1]*normals[2*ed[i]+1];

			double The[3] = { (B[3]*B[3]+B[1]*B[1])*fac,
				-2*(B[2]*B[3]+B[0]*B[1])*fac, (B[2]*B[2]+B[0]*B[0])*fac };

			for (int I=0;I<21;I++)
				for (int J=0;J<21;J++) {
					double HaHb=0.;
					for (int a=0;a<21;a++)
						for (int b=0;b<21;b++) {
							double C_prod=signs[I]*signs[J]*C_glob[441*tri+21*a+I]*C_glob[441*tri+21*b+J];
							for (int r=0;r<3;r++)
								for (int s=0;s<3;s++)
									HaHb += C_prod*The[r]*The[s]*F[9*(21*a+b)+3*r+s];
						}
					triplets.push_back(Eigen::Triplet<double>(argv[I],argv[J],prefac*HaHb));
				}

			top+=5; tri+=1;
		}
	// Convert triplets list to SparseMatrix.
	K_sp.setFromTriplets(triplets.begin(), triplets.end());
	printf("Assembled K.\n");
}

/** Define the global normal orientations */
void mesh::global_normals() {
	// Keep track of edges which have been seen already
	int *seen = new int[ns];
	for (int i=0;i<ns;i++) seen[i]=0;

	int *top=tom;
	double vb[6], l[3], na[6];
	// Loop through triangles
	for (int Ti=0;Ti<n;Ti++) 
	while (top<to[Ti+1]) {
		int ed[3]={top[2],top[4],top[3]};
		int v[3]={Ti,*top,top[1]};
		tri_geo(v, vb, l, na);
		
		for (int i=0;i<3;i++) {
		if (!seen[ed[i]]) {
			normals[2*ed[i]]=na[2*i];
			normals[2*ed[i]+1]=na[2*i+1];
			// Mark this edge as "seen"
			seen[ed[i]]=1;
		}
		}
		top+=5;
	}
	delete[] seen;
}

/** Collects geometry for a given triangle.
*	\param[in] v the indices for the vertices of the triangle.
*	\return vb the vectors defining the sides of the triangle.
*	\return l the lengths of each side.
*	\return na the normal vectors at each side, found by rotating each
*		element of vb by pi/2.
*/
void mesh::tri_geo(int v[3], double* vb, double* l, double* na) {
	double  *v1=xyz+3*v[0], x1=*v1, y1=v1[1],
			*v2=xyz+3*v[1], x2=*v2, y2=v2[1],
			*v3=xyz+3*v[2], x3=*v3, y3=v3[1];
	// Sides of the triangle
	vb[0]=x2-x1; vb[1]=y2-y1;
	vb[2]=x3-x1; vb[3]=y3-y1;
	vb[4]=x3-x2; vb[5]=y3-y2;

	// Lengths of each side
	l[0]=sqrt(vb[0]*vb[0]+vb[1]*vb[1]);
	l[1]=sqrt(vb[2]*vb[2]+vb[3]*vb[3]);
	l[2]=sqrt(vb[4]*vb[4]+vb[5]*vb[5]);

	// Normal vectors
	na[0]=-vb[1]/l[0]; na[1]=vb[0]/l[0];
	na[2]=-vb[3]/l[1]; na[3]=vb[2]/l[1];
	na[4]=-vb[5]/l[2]; na[5]=vb[4]/l[2];
}

/** Get the global indices for a given triangle.
*	\param[in] v the vertices of the triangle.
	\param[in] ed the edges of the triangle. 
	\return argv the global indexing. */
void mesh::get_argv(int* argv, int v[3], int ed[3]) {
	int j=3,j1=9,k;
	for (k=0;k<3;k++) argv[k]=6*v[k]; // Function values
	for (int i=0;i<3;i++) {
		argv[18+i]=6*n+ed[i]; // Normal derivatives
		for (k=1;k<3;k++) {
			argv[j]=6*v[i]+k; // First derivatives
			j++;
		}
		for (k=3;k<6;k++) { // Second derivatives
			argv[j1]=6*v[i]+k;
			j1++;
		}
	}
}

// Build change of bases matrices for each triangle
void mesh::buildC() {
	int *top=tom;
	double D[504], E[504];
	int tri=0,i,j;
	double vb[6], l[3], na[6];
	for (int Ti=0;Ti<n;Ti++) // Loop through triangles
	while (top<to[Ti+1]) {
		// Vertices 1,2,3
		int v[3]={Ti,*top,top[1]};
		tri_geo(v,vb,l,na);
		// Lengths of each side, squared 
		double l2[3];
		for (i=0;i<3;i++) l2[i]=l[i]*l[i];
		// Affine transformation Jacobian
		double B[4]={ vb[0],vb[2], vb[1],vb[3] };
		// Hessian
		double H[9]={	B[0]*B[0], 2*B[0]*B[2], B[2]*B[2],
						B[1]*B[0], B[1]*B[2]+B[0]*B[3], B[2]*B[3],
						B[1]*B[1], 2*B[3]*B[1], B[3]*B[3]	};
		// Normal vectors (un-normalized)
		double Rv[6];
		for (i=0;i<3;i++) {
			Rv[2*i]=na[2*i]*l[i];
			Rv[2*i+1]=na[2*i+1]*l[i];
		}
		// Change of bases for the normal derivatives
		double a[6]={ vb[2]/l2[0], vb[3]/l2[0],
					-vb[0]/l2[1], -vb[1]/l2[1],
			-(vb[0]+vb[2])/(sqrt(2)*l2[2]), -(vb[1]+vb[3])/(sqrt(2)*l2[2]) };

		double f[3], g[3];
		for (i=0;i<3;i++) {
			f[i] = a[2*i]*Rv[2*i] + a[2*i+1]*Rv[2*i+1];
			g[i] = a[2*i]*vb[2*i] + a[2*i+1]*vb[2*i+1];
		}

		// Build D, the left rectangular block matrix
		arr_zeros(D,504);
		for (i=0;i<3;i++) {
			D[24*i+i]=1;
			for (int I=0;I<2;I++) for (int J=0;J<2;J++)
				D[24*(3+2*i+I)+3+2*i+J]=B[2*J+I];
			for (int I=0;I<3;I++) for (int J=0;J<3;J++)
				D[24*(9+3*i+I)+9+3*i+J]=H[3*I+J];
			D[24*(18+i) + 18+i]=f[i];
			D[24*(18+i) + 18+i + 3]=g[i];
		}

		// Build E, the right rectangular block matrix
		arr_zeros(E,504);
		for (i=0;i<18;i++) 
			E[21*i+i]=1;
		for (i=0;i<3;i++)
			E[21*(18+i)+18+i]=l[i];
		// Final "T" block of E
		double T1[9]={-1,1,0, -1,0,1, 0,-1,1};
		double T2[18]={	vb[0],vb[1], vb[0],vb[1], 0,0,
						vb[2],vb[3], 0,0, vb[2],vb[3],
						0,0, vb[4],vb[5], vb[4],vb[5] };
		double wa[9]={	vb[0]*vb[0], 2*vb[0]*vb[1], vb[1]*vb[1],
						vb[2]*vb[2], 2*vb[2]*vb[3], vb[3]*vb[3],
						vb[4]*vb[4], 2*vb[4]*vb[5], vb[5]*vb[5] };
		double T3[27]={	-wa[0],-wa[1],-wa[2], wa[0],wa[1],wa[2], 0,0,0,
						-wa[3],-wa[4],-wa[5], 0,0,0, wa[3],wa[4],wa[5],
						0,0,0, -wa[6],-wa[7],-wa[8], wa[6],wa[7],wa[8] };
		for (i=0;i<3;i++) {
			for (j=0;j<3;j++) E[21*(21+i)+j] = 15*T1[3*i+j]/8;
			for (j=0;j<6;j++) E[21*(21+i)+j+3] = -7*T2[6*i+j]/16;
			for (j=0;j<9;j++) E[21*(21+i)+j+9] = T3[9*i+j]/32;
		}

		// Multiply D and E to make C
		double C[441];
		arr_zeros(C,441);
		for (i=0;i<21;i++) 
		for (j=0;j<21;j++) 
		for (int k=0;k<24;k++)
			C[21*i+j] += D[24*i+k]*E[21*k+j];

		for (int i=0;i<441;i++) C_glob[441*tri+i]=C[i];
		
		top+=5; tri+=1;
	}
}

/** Displace the points in the "z" direction with a Gaussian.
*	NOTE: the Gaussian is not zero on the boundary (w is about 0.36 there
*	for s=0.8, nx=7), so it is not compatible with the clamped BCs. Use
*	clamped_bump() for runs with fix_boundary=true.
*	\param[in] s the side length of the triangles
*	\param[in] nx the number of nodes in the x-direction
*/
void mesh::Gauss_displacement(float s,int nx) {
	const double eps0=-2;
	const double eps1=2/(s*(nx-1));
	// Initialize function values and gradients at all nodes
	for(int i=0;i<n;i++) {
		double x=xyz[3*i], y=xyz[3*i+1];
		double power = exp(-eps1*(x*x+y*y));
		// Displace the z-component
		pts[6*i]+=eps0*power;
		// First derivatives
		pts[6*i+1]+=-eps0*eps1*2*x*power;
		pts[6*i+2]+=-eps0*eps1*2*y*power;
		// Second derivatives
		pts[6*i+3]+=-2*eps0*eps1*(1 - 2*eps1*x*x)*power;
		pts[6*i+4]+=4*eps0*eps1*eps1*x*y*power;
		pts[6*i+5]+=-2*eps0*eps1*(1 - 2*eps1*y*y)*power;
	}

	// Keep track of edges which have been seen already
	int *seen = new int[ns];
	for (int i=0;i<ns;i++) seen[i]=0;

	// Initialize normal derivatives
	double vb[6],l[3],na[6];
	int *top=tom;
	for (int Ti=0;Ti<n;Ti++)
	while (top<to[Ti+1]) {
		int v[3]={Ti,*top,top[1]};
		int ed[3]={top[2],top[4],top[3]};
		double *v1=xyz+3*v[0], x1=*v1, y1=v1[1],
				*v2=xyz+3*v[1], x2=*v2, y2=v2[1],
				*v3=xyz+3*v[2], x3=*v3, y3=v3[1];
		tri_geo(v,vb,l,na); 
		// Midpoints of sides
		double m[6]={	(x2+x1)/2, (y2+y1)/2,
						(x3+x1)/2, (y3+y1)/2,
						(x3+x2)/2, (y3+y2)/2 };
		int j=0;
		for (int i=0;i<3;i++) {
			if (!seen[ed[i]]) {
				pts[6*n+ed[i]] += -2*eps0*eps1*(m[j]*na[j] + m[j+1]*na[j+1])*exp(-eps1*(m[j]*m[j]+m[j+1]*m[j+1]));
				seen[ed[i]]=1;
			}
			j+=2;
		}
		top+=5;
	}
	delete[] seen;
}

/** Displace the points in the "z" direction with a smooth bump that satisfies
*	the clamped boundary conditions:
*		w = amp * f(x) * g(y),  f(x) = (1-x^2/Lx^2)^2,  g(y) = (1-y^2/Ly^2)^2.
*	On x=+-Lx, f=f'=0, so w, w_x, w_y, w_xy, w_yy vanish and only w_xx is
*	nonzero, which is the DOF set_zero_DOF() leaves free on vertical edges
*	(likewise w_yy on y=+-Ly).
*	Assumes a rectangular sheet centered at the origin (call centralize()
*	first) and that the global edge normals are set (call setup_fem() first).
*	\param[in] amp the displacement at the center of the sheet. */
void mesh::clamped_bump(double amp) {
	// Half-widths of the sheet, taken from the mesh itself
	double Lx=0., Ly=0.;
	for(int i=0;i<n;i++) {
		Lx=std::max(Lx,std::abs(xyz[3*i]));
		Ly=std::max(Ly,std::abs(xyz[3*i+1]));
	}

	// The 1D profile (1-x^2/L^2)^2 and its first two derivatives
	auto profile=[](double x,double L,double &f,double &fp,double &fpp) {
		double L2=L*L, u=1-x*x/L2;
		f=u*u;
		fp=-4*x*u/L2;
		fpp=(12*x*x/L2-4)/L2;
	};

	// Function values and derivatives at the nodes
	double f,fp,fpp,g,gp,gpp;
	for(int i=0;i<n;i++) {
		profile(xyz[3*i],Lx,f,fp,fpp);
		profile(xyz[3*i+1],Ly,g,gp,gpp);
		double *p=pts+6*i;
		p[0]+=amp*f*g;
		p[1]+=amp*fp*g;
		p[2]+=amp*f*gp;
		p[3]+=amp*fpp*g;
		p[4]+=amp*fp*gp;
		p[5]+=amp*f*gpp;
	}

	// Normal derivatives at the edge midpoints, along the global edge normals
	for(int i=0;i<n;i++) for(int *eop=eo[i];eop<eo[i+1];eop++) {
		int j=*eop, l=int(eop-eom);
		double mx=0.5*(xyz[3*i]+xyz[3*j]), my=0.5*(xyz[3*i+1]+xyz[3*j+1]);
		profile(mx,Lx,f,fp,fpp);
		profile(my,Ly,g,gp,gpp);
		pts[6*n+l]+=amp*(fp*g*normals[2*l]+f*gp*normals[2*l+1]);
	}
}

void mesh::linear_gradient() {
	// Slope of the gradient
	const double eps=.001;
	// Initialize function values and gradients at all nodes
	for(int i=0;i<n;i++) {
		double x=xyz[3*i], y=xyz[3*i+1];
		// Displace the z-component
		pts[6*i]+=eps*(x+y);
		// First derivatives
		pts[6*i+1]+=eps;
		pts[6*i+2]+=eps;
	}

	// Keep track of edges which have been seen already
	int *seen = new int[ns];
	for (int i=0;i<ns;i++) seen[i]=0;

	// Initialize normal derivatives
	int *top=tom;
	double vb[6], l[3], na[6];
	for (int Ti=0;Ti<n;Ti++)
	while (top<to[Ti+1]) {
		int v[3]={Ti,*top,top[1]};
		int ed[3]={top[2],top[4],top[3]};
		tri_geo(v,vb,l,na);

		int j=0;
		for (int i=0;i<3;i++) {
			if (!seen[ed[i]]) {
				pts[6*n+ed[i]] += eps*(na[j]+na[j+1]);
				seen[ed[i]]=1;
			}
			j+=2;
		}
		top+=5;
	}
	delete[] seen;
}

void mesh::const_displacement() {
	const float eps = .001;
	for (int i=0;i<n;i++) pts[6*i]+=eps;
}

/** Initialize the mesh to take a parabolic shape */
void mesh::parabola() {
	const double eps=0.001;
	// Initialize function values and gradients at all nodes
	for(int i=0;i<n;i++) {
		double x=xyz[3*i], y=xyz[3*i+1];
		// Displace the z-component
		pts[6*i]+=eps*(x*x + x*y + y*y);
		// First derivatives
		pts[6*i+1]+=eps*(2*x+y);
		pts[6*i+2]+=eps*(2*y+x);
		// Second derivatives
		pts[6*i+3]+=eps*2;
		pts[6*i+4]+=eps;
		pts[6*i+5]+=eps*2;
	}

	// Keep track of edges which have been seen already
	int *seen = new int[ns];
	for (int i=0;i<ns;i++) seen[i]=0;

	// Initialize normal derivatives
	double vb[6],l[3],na[6];
	int *top=tom;
	for (int Ti=0;Ti<n;Ti++)
	while (top<to[Ti+1]) {
		int v[3]={Ti,*top,top[1]};
		int ed[3]={top[2],top[4],top[3]};
		double *v1=xyz+3*v[0], x1=*v1, y1=v1[1],
				*v2=xyz+3*v[1], x2=*v2, y2=v2[1],
				*v3=xyz+3*v[2], x3=*v3, y3=v3[1];
		tri_geo(v,vb,l,na);
		// Midpoints of sides
		double m[6]={	(x2+x1)/2, (y2+y1)/2,
						(x3+x1)/2, (y3+y1)/2,
						(x3+x2)/2, (y3+y2)/2 };
		int j=0;
		for (int i=0;i<3;i++) {
			if (!seen[ed[i]]) {
				pts[6*n+ed[i]] += eps*(na[j]*(2*m[j]+m[j+1]) + na[j+1]*(2*m[j+1]+m[j]));
				seen[ed[i]]=1;
			}
			j+=2;
		}
		top+=5;
	}
	delete[] seen;
}

void mesh::arr_zeros(double *A,int size) {
	for (int i=0;i<size;i++) A[i]=0.;
}

void mesh::print_triangle_table() {
    int *top=tom;
    for(int i=0;i<n;i++) {
        while(top<to[i+1]) {
            printf("(%d,%d,%d)\n",i,*top,top[1]);
            top+=5;
        }
    }
}

void mesh::print_pts(double *pt_array) {
	for (int i=0;i<n;i++) {
	for (int k=0;k<6;k++) {
		double *pt=pt_array+6*i;
		printf("%g ",pt[k]);
	}
	printf("\n");
	}
	printf("Edges\n");
	for (int i=0;i<ns;i++) printf("%g ",pt_array[6*n+i]);
	printf("\n\n");
}

void mesh::checkK(std::ofstream& File) {
	Eigen::MatrixXd K_dense(K_sp);
	for (int i=0;i<K_dense.rows();i++) {
		for (int j=0;j<K_dense.cols();j++) {
			double diff = abs(K_dense(i,j) - K_dense(j,i));
			if (diff > 1e-13)
				printf("Stiffness symmetry break. diff=%g\n", diff);
		}
	}

	Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> Kcheck(K_dense);
	Eigen::VectorXd solver_evals = Kcheck.eigenvalues();

	printf("Eigenvalues 8-14:\n");
	for(int i=8;i<15;i++)
		printf("%g\n",solver_evals[i]);

	//std::cout << "Smallest 15 eigenvalues:" << " " << solver_evals.head(15) << "\n";
}

/** Investigate the eigenvectors of K corresponding to small eigenvalues. */
void mesh::check_kernel_K() {
	//// Setup an output directory in which to store the eigenvectors. ////

    // Allocate space for the directory filename and copy it. Allocate additional
    // space for assembling the output filenames.
	const char *odir_= "kernel.odr";
	size_t l=strlen(odir_)+1;
    char *eval_odir=new char[2*l+32];
	memcpy(eval_odir,odir_,sizeof(char)*l);
    char *eval_obuf=eval_odir+l;

    // Make the output directory if it doesn't already exist
    mkdir(eval_odir,S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);

    // Save the mesh topology
    sprintf(eval_obuf,"%s/topo",eval_odir);
    output_topology(eval_obuf);

	// Identify the eigenvalues smaller than a tolerance value
	Eigen::MatrixXd K_dense(K_sp);
	Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> Kcheck(K_dense);
	const double tol = 1e-16;
	Eigen::VectorXd evals = Kcheck.eigenvalues();

	if(Kcheck.eigenvalues().size()!=Adof2) printf("ERROR: There aren't enough eigenvalues of K.\n");
	double out[8*n+ns];
	int k=0; 
	for (int i=0;i<Adof2; ++i) {
		if (Kcheck.eigenvalues()[i] <= tol) {
			sprintf(eval_obuf,"%s/evec.%d",eval_odir,k);
			FILE *fp=safe_fopen(eval_obuf,"wb");
			Eigen::VectorXd evec=Kcheck.eigenvectors().col(i);
			double *evec_data = evec.data();
			for(int j=0;j<n;j++) {
				out[8*j]=xyz[3*j]; out[8*j+1]=xyz[3*j+1];
				for(int l=0;l<6;l++) out[8*j+2+l]=evec_data[6*j+l];
			}
			for(int k=0;k<ns;k++) out[8*n+k]=evec_data[6*n+k];

			fwrite(out,sizeof(double),8*n+ns,fp);
			fclose(fp);

			printf("Successfull output of the %dth eigenvector for the eigenvalue %g.\n",i+1,evals[i]);
			k+=1;
		}
	}
	delete [] eval_odir;
}

void mesh::stability_diagnostic() {
	printf("\n....Entering stability diagnostic....\n");
	// Investigate spectral radius of the linear system.
	// Look for lambda_max, Kx = lambda Mx
	// => M^{-1}Kx = lambda x 
	Eigen::MatrixXd K_dense(K_sp);
	Eigen::MatrixXd M_dense(M_sp);
	// Debug
	std::ofstream outputFile("Mass matrix.csv");
	for (int i = 0; i < M_dense.rows(); i++) {
		for (int j = 0; j < M_dense.cols(); j++) {
			outputFile << M_dense(i, j) << " ";
		}
		outputFile << std::endl;
	}
	outputFile.close();
	// Debug
	std::ofstream outputFile1("Stiffness matrix.csv");
	for (int i = 0; i < K_dense.rows(); i++) {
		for (int j = 0; j < K_dense.cols(); j++) {
			outputFile1 << K_dense(i, j) << " ";
		}
		outputFile1 << std::endl;
	}
	outputFile1.close();
 
	Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> solver(K_dense, M_dense);
	if (solver.info() != Eigen::Success) {
		printf("Stability diagnostic failed\n");
		exit(1);
	}

	Eigen::VectorXd eigenvalues=solver.eigenvalues();
	std::cout << "Largest eigenvalue of M^{-1}K = "
			<< eigenvalues.maxCoeff() << "\n";

	printf("....End stability diagnostic....\n\n");
}

/** Computes the time derivative of the state for the explicit solver. The
 * input state is not modified; the clamped boundary conditions are applied
 * to the output, so that clamped DOFs have zero rate of change.
 * \param[in] t_ the current time (unused).
 * \param[in] in the state: positions, then velocities.
 * \param[out] out the time derivative: velocities, then accelerations. */
void mesh::mesh_ff(double t_,const double *in,double *out) {
    double *acc=out+Adof2;
    int i;
	// Add biharmonic term from FEM computations
	Eigen::VectorXd Kq=Eigen::VectorXd::Zero(Adof2);
	Kq_multiply(in,Kq);

	Eigen::VectorXd f_sum=Eigen::VectorXd::Zero(Adof2);
	Eigen::VectorXd av=Eigen::VectorXd::Zero(Adof2);
	const double *vp=in+Adof2;
	for (i=0;i<Adof2;i++)
		f_sum[i] = -Kq[i]-drag*vp[i];
	// Zero out the boundary DOFs on the RHS, so the boundary acceleration is zero
	for(int k : bnd_dofs) f_sum[k]=0.;

	// Cholesky direct solver, a = M^-1*f
	av=Asolver.solve(f_sum);
	if (Asolver.info()!=Eigen::Success) {
		printf("Matrix solving failed\n");
		exit(1);
	}
	std::memcpy(acc,av.data(),Adof2*sizeof(double));
	
	// Assemble the velocities in the first part of the out array, holding
	// the clamped DOFs fixed
	for(i=0;i<Adof2;i++) out[i]=in[Adof2+i];
	for(int k : bnd_dofs) out[k]=0.;
}

/** Defines the LHS matrix involved in the solve for the implicit linear trapezoid solver. */
void mesh::mesh_mat_assemble(double dt) {
	double m=dt/2;

	// Define the matrix for the linear solve
	Eigen::SparseMatrix<double,Eigen::RowMajor> A(Adof2,Adof2);
	Eigen::SparseMatrix<double,Eigen::RowMajor> I(Adof2,Adof2);
	I.setIdentity();

	A = (2/dt)*M_sp + drag*I + m*K_sp;
	// Check that A is sparse enough to continue.
	double density = static_cast<double>(A.nonZeros()) / A.size();
	printf("The implicit solver matrix density is equal to %g before set_zero.\n",
			density);
	// Set boundary conditions in the matrix
	set_zero_DOF(A);
	printf("The implicit solver matrix density is equal to %g.\n",density);
	if (density > 0.3) {
		printf("Error here: A is way too dense.\n");
		exit(1);
	}

	// Factorize sparse matrix using the LLT Cholesky factorization
	Asolver.analyzePattern(A);
	Asolver.factorize(A);
	if (Asolver.info()!=Eigen::Success) {
		printf("Mass matrix factorization failed\n");
		exit(1);
	}
}

/** Computes the right-hand side of the implicit solve (for a linear problem) */
void mesh::mesh_FF(double dt,double *in,double *out) {
	double m=dt/2, *acc=out+Adof2, *v=in+Adof2;
	int i;

	// First, solve the velocity step. 
	Eigen::VectorXd Kq=Eigen::VectorXd::Zero(Adof2);
	Eigen::VectorXd Kv=Eigen::VectorXd::Zero(Adof2);
	Kq_multiply(in,Kq);
	Kq_multiply(v,Kv);
	Eigen::VectorXd f_sum=Eigen::VectorXd::Zero(Adof2);
	Eigen::VectorXd dv_e=Eigen::VectorXd::Zero(Adof2);
	for (i=0;i<Adof2;i++)
		f_sum[i] = -2*Kq[i]-dt*Kv[i]-2*drag*v[i];
	// Zero out the boundary DOFs on the RHS
	for(int k : bnd_dofs) f_sum[k]=0.;
	// Do the solve
	dv_e=Asolver.solve(f_sum);
	if (Asolver.info()!=Eigen::Success) {
		printf("Matrix solving failed\n");
		exit(1);
	}
	std::memcpy(acc,dv_e.data(),Adof2*sizeof(double));

	// Second, solve the position step, setting the position and velocity
	// changes to zero on the boundary
	for(i=0;i<Adof2;i++) out[i]=m*acc[i]+dt*v[i];
	for(int k : bnd_dofs) {out[k]=0.; acc[k]=0.;}
}

/** Computes the biharmonic term from sheet mechanics.
 * \param[in] in the mesh degrees of freedom. */
void mesh::Kq_multiply(const double *in,Eigen::VectorXd &Kq) {
	// Copy "in" into Eigen vector
	// .eval() creates a copy so that "in" is not modified
	Eigen::VectorXd in_e = Eigen::Map<const Eigen::VectorXd>(in, Adof2).eval();

	// Do a matrix-vector product with K
	Kq = K_sp*in_e;
}

/** Computes the energy.
 * \param[in] in the mesh point positions. */
double mesh::energy(double t_,double *in) {

    // Compute energies due to edge springs
    /*double en=bsheet_model?energy_bsheet(in):energy_springs(in);

    // Add energies due to external potentials
    for(int i=0;i<n_ep;i++) en+=ex_pot[i]->energy(t_,n,in);
    return en;*/
    return 0;
}

/** Translates the reference mesh so that its centroid is at the origin. Only
 * the reference coordinates xyz are moved: the Argyris DOFs in pts describe
 * the displacement away from the reference sheet, and a rigid translation
 * of the reference changes neither the displacement nor its derivatives.
 * \param[out] (wx,wy,wz) the variance of the reference node positions in
 *                        each coordinate, after the translation. */
void mesh::centralize(double &wx,double &wy,double &wz) {
    double sx=0.,sy=0.,sz=0.,fac=1./static_cast<double>(n);

    // Compute the centroid
    for(double *p=xyz;p<xyz+3*n;p+=3) {
        sx+=*p;sy+=p[1];sz+=p[2];
    }
    sx*=fac;sy*=fac;sz*=fac;

    // Displace the mesh so its centroid is at the origin, and compute the
    // variance of the vertices in each coordinate
    wx=wy=wz=0;
    for(double *xy=xyz;xy<xyz+3*n;xy+=3) {
        *xy-=sx;xy[1]-=sy;xy[2]-=sz;
        wx+=*xy*(*xy);wy+=xy[1]*xy[1];wz+=xy[2]*xy[2];
    }
    wx*=fac;wy*=fac;wz*=fac;
}

/** Adds in the contact forces between nodes in the mesh.
 * \param[in] in the mesh point positions.
 * \param[in] out the mesh point accelerations (cumulative). */
 /*void mesh::contact_forces(double *in,double *out) {
	 double *acc=out+3*n,K=100;
	 const double diamsq=diam*diam,
				  screen=6,screensq=screen*screen;

	 // Build the proximity grid data structure
	 pg.setup(in,n);
	 pg.populate(in,n);

	 // Loop over all of the balls in the simulation
	 for(int i=0;i<n;i++) {

		 // Determine the grid subregion that could possibly interact with this
		 // ball
		 int li,ui,lj,uj,lk,uk;
		 pg.subregion(in+3*i,diam,li,ui,lj,uj,lk,uk);

		 for(int ck=lk;ck<=uk;ck++) for(int cj=lj;cj<=uj;cj++) {
			 for(int ci=li;ci<=ui;ci++) {
				 int ijk=ci+pg.m*(cj+pg.n*ck);

				 // Loop over all mesh points in this block
				 point_info *pip=pg.p[ijk],*pie=pip+pg.co[ijk];
				 for(;pip<pie;pip++) if(pip->id>i) {
					 double dx=pip->x-in[3*i],dy=pip->y-in[3*i+1],dz=pip->z-in[3*i+2],
							rsq=dx*dx+dy*dy+dz*dz;

					 // If the mesh point is in contact then compute the acceleration
					 // contribution
					 if(rsq<diamsq) {

						 // Rule out nearby points on the mesh using initial positions
						 int i2=pip->id;
						 double *q=sh_pts+3*i,
								*r=sh_pts+3*i2,
								ex=q[0]-r[0],
								ey=q[1]-r[1],
								ez=q[2]-r[2];

						 // If the points are far away from each other in the
						 // mesh coordinates, then apply a contact force
						 if(ex*ex+ey*ey+ez*ez>screensq) {
							 double fac=K*(1-diam/sqrt(rsq));
							 dx*=fac;dy*=fac;dz*=fac;
							 acc[3*i]+=dx;
							 acc[3*i+1]+=dy;
							 acc[3*i+2]+=dz;
							 acc[3*i2]-=dx;
							 acc[3*i2+1]-=dy;
							 acc[3*i2+2]-=dz;
						 }
					 }
				 }
			 }
		 }
	 }
 }*/

/*void mesh::damp_force(double *in,double *acc,int i,int k) {
    double *ii=in+3*(i+n),*ik=in+3*(k+n),*ai=acc+3*i,*ak=acc+3*k,
           dx=*ii-*ik,dy=ii[1]-ik[1],dz=ii[2]-ik[2];

    // Add the force contributions to the two vertices
    *ai-=dx*B;ai[1]-=dy*B;ai[2]-=dz*B;
    *ak+=dx*B;ak[1]+=dy*B;ak[2]+=dz*B;
}*/

/*void mesh::repulsive_force(double *in,double *acc,int i,int k) {
    double *ii=in+3*i,*ik=in+3*k,*ai=acc+3*i,*ak=acc+3*k,
           dx=*ii-*ik,dy=ii[1]-ik[1],dz=ii[2]-ik[2],
           r=sqrt(dx*dx+dy*dy+dz*dz);

    if(r<sigma) {
        //printf("%d %d %.4f %.4f\n",i,k,r,sigma);
        //double rs=sigma/r-1; // linear spring
        double xinv=sigma/(r-sigma),rs=exp(xinv)*xinv*xinv*(sigma/r); // differentiable test function

        // Add the force contributions to the two vertices
        dx*=rs*K;dy*=rs*K;dz*=rs*K;
        *ai+=dx;
        ai[1]+=dy;
        ai[2]+=dz;
        *ak-=dx;
        ak[1]-=dy;
        ak[2]-=dz;
    }
}*/

/** Adds an external potential to the class.
 * \param[in] ep a pointer to the potential to add. */
void mesh::add(ext_potential *ep) {
    if(n_ep==max_ep) {
        fputs("Too many external potentials\n",stderr);
        exit(1);
    }
    ex_pot[n_ep++]=ep;
}