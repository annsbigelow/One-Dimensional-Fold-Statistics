#ifndef MESH_HH
#define MESH_HH

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

#include "../crumple/common.hh"
#include "../crumple/rk4.hh"
#include "mesh_param.hh"
#include "../crumple/ext_potential.hh"
#include "../crumple/p_grid.hh"
#include "pre_comps.hh"
#include "trapezoid.hh"
#include "displacement.hh"

#include <gsl/gsl_vector.h>
#include <gsl/gsl_multimin.h>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCholesky>
#include <Eigen/Dense>

double mesh_f(const gsl_vector *v,void *params);
void mesh_df(const gsl_vector *v,void *params,gsl_vector *df);
void mesh_fdf(const gsl_vector *x,void *params,double *f,gsl_vector *df);

// Bit flag to signify a mesh point without a full loop of triangles
const unsigned int bflag=1<<31;

// Maximum number of allowed external potentials
const int max_ep=4;

/** A refinement of a triangle mesh into np^2 sub-triangles per triangle,
 * built by mesh::setup_refinement() for the curvy (bendy) triangle
 * visualization in unpack. The refined topology is stored in the same format as a
 * coarse mesh (n, nc, ncn with bflag, anticlockwise edm). Refined node
 * numbering: the n coarse vertices first; then np-1 points per coarse edge
 * l=(a,b), a<b, at n+(np-1)l+k-1 for the k-th point counted from a; then
 * (np-1)(np-2)/2 interior points per coarse triangle. */
struct refinement {
	/** The number of sub-intervals per coarse edge. */
	int np;
	/** The number of refined nodes and refined connections. */
	int n,nc;
	/** The refined connection numbers (bflag set on boundary nodes). */
	unsigned int *ncn;
	/** The refined connections, an anticlockwise list for each node. */
	int *edm;
	/** Where each refined node's value comes from, three ints per node:
	 * (-1,v,0) for coarse vertex v, or (t,i,j) for the point
	 * v0+(i/np)(v1-v0)+(j/np)(v2-v0) of coarse triangle t. */
	int *src;
	/** For each coarse triangle, its vertices (v0,v1,v2) and its edges in
	 * the Argyris local order (e01,e20,e12), as used by calculate_q. */
	int *tv,*ted;
	refinement() : ncn(NULL), edm(NULL), src(NULL), tv(NULL), ted(NULL) {}
	~refinement() {
		delete [] ncn; delete [] edm; delete [] src;
		delete [] tv; delete [] ted;
	}
};

class mesh : public mesh_param {
    public:
        /** The total number of nodes. */
        int n;
        /** The total number of connections. */
        int nc;
        /** The total number of springs. */
        int ns;
        /** The total number of triangles. */
        int ntri;
        /** The total number of "hinge" edges. */
        int nh;
        /** The total number of external potentials. */
        int n_ep;
        /** Pointers to external potentials. */
        ext_potential* ex_pot[max_ep];
        /** The reference mesh. */
        double *xyz;
        /** The node positions. */
        double *pts;
        /** The node velocities. */
        double *vel;
        /** The number of connections by node. */
        unsigned int *ncn;
        /** Pointers to the general connection information. */
        int **ed;
        /** Memory for the general connection information. */
        int *edm;
        /** Pointers to the one-sided connection information. */
        int **eo;
        /** Memory for the one-sided connection information. */
        int *eom;
        /** Pointers to the triangular elements of the mesh. */
        int **to;
        /** Memory for the triangular elements of the mesh. */
        int *tom;
		/** Argyris degrees of freedom */
		int Adof;
		/** Half the Argyris degrees of freedom */
		int Adof2;
		/** Argyris stiffness matrix */
		Eigen::SparseMatrix<double, Eigen::RowMajor> K_sp;
        /** Argyris mass matrix */
        Eigen::SparseMatrix<double, Eigen::RowMajor> M_sp;
        // Sparse Cholesky solver
	    Eigen::SimplicialLLT<Eigen::SparseMatrix<double> > Asolver;
		/** Argyris change of bases matrix */
		double *C_glob;
		/** Global normal vectors to edges */
		double *normals;
		/** Whether to use quadrature or exact integration for the FEM. */
		bool quadrature;
        /** Whether to use the implicit solve or explicit */
        bool implicit;
		/** Gauss-Legendre quadrature points */
		double *xi;
		/** Gauss-Legendre quadrature weights */
		double *w;
		/** Number of partitions along an edge for curvy visualization. */
		int np;
		/** The refined mesh data, if built (see setup_refinement()). */
		refinement *ref;
		/** Whether setup_fem() has run. */
		bool fem_built;
		/** Whether each DOF is fixed by the clamped boundary conditions
		 * (built by setup_boundary()). */
		std::vector<char> bnd_mask;
		/** The indices of the DOFs fixed by the clamped boundary conditions. */
		std::vector<int> bnd_dofs;

        mesh(mesh_param &mp,const char* filename);
        mesh(mesh_param &mp,const char* f_topo,const char* f_pts);
        mesh(mesh_param &mp,int n_,int nc_,unsigned int *ncn_,int *edm_,double *xyz_);
        virtual ~mesh();
        void mesh_ff(double t_,const double *in,double *out);
        void mesh_FF(double dt,double *in,double *out);
        void mesh_mat_assemble(double dt);
        void mesh_init() {};
        void mesh_print_dense(int fr,double t_,double *in);
		void mesh_print_last_step();
        void centralize(double &wx,double &wy,double &wz);
        void read_topology(FILE *fp);
        void read_positions(FILE *fp);
        void setup_springs();
        void reset_relaxed();
        //void contact_forces(double *in,double *out);
        void print_triangle_table();
        double energy(double t_,double *in);
        int bandwidth();
        void add(ext_potential *ep);
		void gen_spring_params_rec(double* out,double mu,double sig,int nx,int ny);
		/** Roughness (deformation) functions */
		void Sq_Sa(double& Sq,double& Sa,int nx,int ny);
		void Sdq_Sdr(double &Sdq,double &Sdr,int nx,int ny,double sed);
		double tot_area_rec(int nx,int ny);
		int find_pos_rec(int &i, int &j,int nx);
		bool inside(int i,int j,int nt,int ny,int sub);
		/** Small FEM helper functions */
		void build_matrices();
		void setup_fem();
		void print_pts(double* pt_array);
		void arr_zeros(double* A, int size);
		void Kq_multiply(const double* in,Eigen::VectorXd &Kq);
		void get_argv(int* argv, int v[3], int ed[3]);
		void tri_geo(int v[3], double* vb, double* l, double* na);
		void check_dofs();
		void check_normals();
		double hatL(int k,int mode,int d,int l);
		void khat2k(double B[4],double x1,double y1,double xhat,double yhat,double &x,double &y);
		void k2khat(double B[4],double detF,double x1,double y1,
					double &xhat,double &yhat,double x,double y);
		void nhat2n(double B[4],double detF,double nhatx,double nhaty,double &nx,double &ny);
		void invert_C(int tri,double C_inv[441],double C[441]);
		void setup_boundary();
		void set_zero_DOF(Eigen::SparseMatrix<double, Eigen::RowMajor> &Mat);
		void stability_diagnostic();
		void check_kernel_K();
		void checkK(std::ofstream &File);
		/** Initial displacement functions. add_displacement() is the general
		*	one; the others are shorthands for particular shapes. */
		template<class F> void add_displacement(F f);
		void half_widths(double &Lx,double &Ly);
		void Gauss_displacement(double amp,double k);
		void clamped_bump(double amp);
		void linear_gradient(double a,double b);
		void const_displacement(double c);
		void parabola(double a,double b,double c);
		/** FEM Matrix Assembly functions */
		void setup_fem_matrices();
		void buildC();
		void assemble_K();
		void assemble_M();
		void global_normals();
		/** Curvy triangle visualization */
		void interpolate(double **edp_vals,double *ed_vals);
		void grads(double x,double y,double mx[21],double my[21]);
		void arg_grads(double x,double y,double dx[21],double dy[21]);
		double phys_phi_eval(int tri,int j,double phi[21]);
		void calculate_q(const double *in,int v[3],int ed[3],int tri,int i, int j,
						double &physx,double &physy,double &soln);
		void triangle_interpolate(int* new_pts,int tri,int v[3],int ed[3],double **edp_vals,double *ed_vals);
		void fill_ed_vals(double *pt,int tri,int v[3],int ed[3],int i,int j);
		void setup_refinement();
		void eval_refinement(const double *in,double *dvals);
		mesh* refined_mesh(const double *in);
		void write_all_dofs(int fr,const double *in);
		
		/** Quadrature helper functions */
		void setup_quad_matrices();
		/** Mass matrix assembly (with quadrature) functions */
		void assembleM_quad();
			void monomials(double x, double y, double z[21]);
			void arg_z(double x, double y, double phi[21]);
			double mass_integral(double GL[21][6][6], int tri, int I, int J);
		/** Stiffness matrix assembly (with quadrature) functions */
		void assembleK_quad();
			void ders(double x, double y, double mxx[21],double mxy[21],double myy[21]);
			void arg_ders(double x, double y, double xx[21], double xy[21], double yy[21]);
			double stiff_integral(double xxGL[21][6][6], double xyGL[21][6][6], double yyGL[21][6][6],
							double The_inv[3][3], int tri,
							int I, int J);
			double laplace(double xxGL[21][6][6],double xyGL[21][6][6],double yyGL[21][6][6],
							int j,int i, 
							double The_inv[3][3],int tri,
							int I,int a);

        //void accel_repulsive(double *in,double *acc);
        void check_deriv(double t_);
        inline void draw_nodes(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_nodes(fp);
            fclose(fp);
        }
        void draw_nodes(FILE *fp=stdout);
        inline void draw_nodes_pov(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_nodes_pov(fp);
            fclose(fp);
        }
        void draw_nodes_pov(FILE *fp=stdout);
        inline void draw_mesh_gnuplot(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_mesh_gnuplot(fp);
            fclose(fp);
        }
        void draw_mesh_gnuplot(FILE *fp=stdout);
		void draw_mesh_gnuplot_curvy(FILE *fp=stdout);
        inline void draw_mesh_pov(const char *filename,bool normals=true) {
            FILE *fp=safe_fopen(filename,"w");
            draw_mesh_pov(fp);
            fclose(fp);
        }
        void draw_mesh_pov(FILE *fp=stdout,bool normals=true);
        inline void draw_cylinders_pov(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_cylinders_pov(fp);
            fclose(fp);
        }
        void draw_cylinders_pov(FILE *fp=stdout);
        inline void output_topology(const char *filename) {
            FILE *fp=safe_fopen(filename,"wb");
            output_topology(fp);
            fclose(fp);
        }
        void output_topology(FILE *fp);
        inline void edge_diagnostic(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            edge_diagnostic(fp);
            fclose(fp);
        }
        void edge_diagnostic(FILE *fp=stdout);
        inline void output_positions(const char *filename) {
            FILE *fp=safe_fopen(filename,"wb");
            output_positions(fp);
            fclose(fp);
        }
        void output_positions(FILE *fp);
        void output_positions(int l);
        inline void output_velocities(const char *filename) {
            FILE *fp=safe_fopen(filename,"wb");
            output_velocities(fp);
            fclose(fp);
        }
        void output_velocities(FILE *fp);
        void output_velocities(int l);
        void edge_diagnostic();
        void setup_output_dir(const char* odir);
        void minimize_energy(double t_);
        inline double fun(double *in) {
            return energy(fzt,in);
        }
        inline void dfun(double *in,double *out) {
            for(int i=0;i<Adof2;i++) out[i]=0.;
            for(int i=0;i<Adof2;i++) out[i]=-out[i];
        }
    private:
        /** The output directory filename, if present. */
        char *odir;
        /** The buffer for assembling output filenames, if present. */
        char *obuf;
        /** A reference to the proximity grid data structure. */
        proximity_grid pg;
        /** "Frozen" time point, needed when halting simulation to perform
        derivative checks or energy minimization. */
        double fzt;
        void normal_vector(int i,double &x,double &y,double &z);
        void n_vec_contrib(double &x,double &y,double &z,int i,int j,int k);
        int edge_mark(int i,int *edp);
        void cyl_print(FILE *fp,int i,int j);
        void edge_force(double *in,double *acc,int i,int k);
        //void damp_force(double *in,double *acc,int i,int k);
        //void repulsive_force(double *in,double *acc,int i,int k);
        int edge_lookup(int i,int j);
        void min_message(int &piter,int iter,gsl_multimin_fdfminimizer *s,double &t0);
        inline bool find_unmarked(int j,int *&p) {
            for(p=ed[j];p<ed[j+1];p++) if((*p&bflag)==0) return true;
            return false;
        }
        inline int ind(int i,int j,int ldab,int kd) {
            return((i+kd-j)+j*ldab);
        }
        void spatial_sort(int *s,int N,int offset);
        void width(int *s,int N,double &wx,double &wy,double &wz);
};

/** Add the displacement w(x,y) given by f (see displacement.hh) to the
*	Argyris DOFs in pts: w and its derivatives at each vertex, and the
*	derivative along the global edge normal at each edge midpoint. Adds with
*	+=, so successive calls superpose. Requires setup_springs() and
*	setup_fem() (for the edge table and the global normals).
*	\param[in] f a callable with wderivs f(double x,double y). */
template<class F>
void mesh::add_displacement(F f) {
	if(normals==NULL) {
		fputs("Global normals not set up: call setup_fem() first\n",stderr);
		exit(1);
	}
	for(int i=0;i<n;i++) {
		wderivs d=f(xyz[3*i],xyz[3*i+1]);
		double *p=pts+6*i;
		p[0]+=d.w;p[1]+=d.wx;p[2]+=d.wy;
		p[3]+=d.wxx;p[4]+=d.wxy;p[5]+=d.wyy;
	}
	for(int i=0;i<n;i++) for(int *eop=eo[i];eop<eo[i+1];eop++) {
		int j=*eop,l=int(eop-eom);
		wderivs d=f(0.5*(xyz[3*i]+xyz[3*j]),0.5*(xyz[3*i+1]+xyz[3*j+1]));
		pts[6*n+l]+=d.wx*normals[2*l]+d.wy*normals[2*l+1];
	}
}

/** Class to set up a mesh with the RK4 integrator. */
class mesh_rk4 : public mesh, public rk4 {
    public:
        mesh_rk4(mesh_param &mp,const char* filename) : mesh(mp,filename), rk4() {
            allocate(Adof,pts);
        }
        mesh_rk4(mesh_param &mp,const char* f_topo,const char* f_pts) : mesh(mp,f_topo,f_pts), rk4() {
            allocate(Adof,pts);
        }
        virtual void ff(double t_,double *in,double *out) {mesh_ff(t_,in,out);}
        virtual void init(double *q) {mesh_init();}
        virtual void print_dense(int fr,double t_,double *in) {mesh_print_dense(fr,t_,in);}
		virtual void print_step() {mesh_print_last_step();}
};

/** Class to set up a mesh with a trapezoid integrator. */
class mesh_trap : public mesh, public trapezoid {
    public: 
        mesh_trap(mesh_param &mp,const char* filename) : mesh(mp,filename), trapezoid() {
            allocate(Adof,pts);
        }
        mesh_trap(mesh_param &mp,const char* f_topo,const char* f_pts) : mesh(mp,f_topo,f_pts), 
                    trapezoid() {
            allocate(Adof,pts);
        }
        virtual void FF(double dt,double *in,double *out) {mesh_FF(dt,in,out);}
        virtual void print_step(int fr,double t_,double *in) {mesh_print_dense(fr,t_,in);}
        virtual void mat_assemble(double dt) {mesh_mat_assemble(dt);}
};

#endif
