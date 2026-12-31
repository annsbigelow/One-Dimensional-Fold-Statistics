#include <cstring>
#include <fstream>
#include <iomanip>

#include "mesh.hh"

#include <Eigen/Dense>

/** Check that the physical Argyris basis functionals are "nodal" -- 
	in the sense that they are 1 and 0 when they should be. */
void mesh::check_dofs() {
	double bigL[ntri][21][21];
	std::ofstream outputFile("L.csv");

	// Loop through triangles
	int *top=tom,tri=0;
	for(int Ti=0;Ti<n;Ti++) {
		while(top<to[Ti+1]) {
			// L[i][j] = L_i(N_j) for the current triangle.
			double L[21][21];
			for(int a=0;a<21;a++) for(int b=0;b<21;b++) L[a][b]=0;

			// Invert C using Eigen
			double C_inv[441], C[441];
			invert_C(tri,C_inv,C);
			
			// Fill L_i(N_j)
			int m,l,mode,d,k;
			for(int i=0;i<21;i++) {
				for(int j=0;j<21;j++) {
					k=0;
					// Vertex-value functionals
					mode=0; d=0;
					for(m=0;m<3;m++) { // Loop through vertices
						double sum=0.;
						for(l=0;l<21;l++) { // Loop through reference basis functions
							sum+=C[21*l+j]*hatL(m,mode,d,l);
						}
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
					}
					// Vertex-gradient functionals
					mode=1;
					for(m=0;m<3;m++) { 
						double sum=0.;
						d=0; // x-partial derivative
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
						sum=0.;
						d=1; // y-partial derivative
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
					}
					// Vertex-Hessian functionals
					mode=2;
					for(m=0;m<3;m++) { 
						double sum=0.;
						d=0; // xx-derivative
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
						sum=0.;
						d=1; // xy-derivative
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
						sum=0.;
						d=2; // yy-derivative
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
					}
					// Edge-normal functionals 
					mode=3; d=0;
					for(m=0;m<3;m++) { // Loop through edges
						double sum=0.;
						for(l=0;l<21;l++) sum+=C[21*l+j]*hatL(m,mode,d,l);
						L[i][j]+=C_inv[21*i+k]*sum;
						k++;
					}
				}
			}

			for(int a=0;a<21;a++) for(int b=0;b<21;b++) bigL[tri][a][b]=L[a][b];
			top+=5; tri++;
		}
	}
	double val;
	for(int T=0;T<ntri;T++) {
		for(int a=0;a<21;a++){
			for(int b=0;b<21;b++) {
				val=bigL[T][a][b];
				if(std::abs(val)<1e-13) val=0.;
				outputFile << val << " ";
			}
			outputFile << std::endl;
		}
		outputFile << std::endl;
	}
	outputFile.close();
	printf("DOF matrix outputted to .csv file.\n");

	// Output the same matrix for the reference triangle
	double L_ref[21][21];
	double x[3]={0,1,0}, y[3]={0,0,1};
	double ptx,pty,phi_ref[21],phi_refx[21],phi_refy[21];
	double phi_refxx[21], phi_refxy[21], phi_refyy[21];
	// Vertex-valued DOFs
	for(int k=0;k<3;k++) {
		ptx=x[k]; pty=y[k];
		arg_z(ptx,pty,phi_ref);
		arg_grads(ptx,pty,phi_refx,phi_refy);
		arg_ders(ptx,pty,phi_refxx,phi_refxy,phi_refyy);
		for(int j=0;j<21;j++) {
			L_ref[k][j]=phi_ref[j];
			L_ref[3+2*k][j]=phi_refx[j]; L_ref[3+2*k+1][j]=phi_refy[j];
			L_ref[9+3*k][j]=phi_refxx[j]; 
			L_ref[9+3*k+1][j]=phi_refxy[j]; L_ref[9+3*k+2][j]=phi_refyy[j];
		}
	}
	// Edge-normal DOFs
	double mx[3]={.5,0,.5}, my[3]={0,.5,.5};
	double n_ref[6]={ 0,1,-1,0,-1/sqrt(2),-1/sqrt(2) },dn;
	for(int k=0;k<3;k++) {
		ptx=mx[k]; pty=my[k];
		arg_grads(ptx,pty,phi_refx,phi_refy);
		for(int j=0;j<21;j++) {
			dn=n_ref[2*k]*phi_refx[j]+n_ref[2*k+1]*phi_refy[j];
			L_ref[18+k][j]=dn;
		}
	}
	std::ofstream outputFile1("L ref.csv");

	for(int a=0;a<21;a++){
		for(int b=0;b<21;b++) {
			val=L_ref[a][b];
			if(std::abs(val)<1e-13) val=0.;
			outputFile1 << val << " ";
		}
		outputFile1 << std::endl;
	}
	outputFile1.close();
	printf("Reference DOF matrix outputted to .csv file.\n");
}

void mesh::check_normals() {
	double mrefx[3]={0.5,0,0.5}, mrefy[3]={0,0.5,0.5};
	
	// Debug
	std::ofstream Cfile("C0.csv");
	Cfile << std::setprecision(17);

	int *top=tom,tri=0;
	double vb[6],l[3],na[6];
	for(int Ti=0;Ti<n;Ti++) while(top<to[Ti+1]) {
		printf("Triangle %d\n\n",tri);
		int v[3] = { Ti,*top,top[1] };
		tri_geo(v,vb,l,na);
		double B[4]={ vb[0],vb[2],vb[1],vb[3] };
		double detF = vb[0]*vb[3] - vb[2]*vb[1];

		double xhat, yhat;
		for(int e=0;e<3;e++) { // Loop through edges
			printf("Edge %d\n",e);
			printf("Normal (%g,%g)\n",na[2*e],na[2*e+1]);
			xhat=mrefx[e]; yhat=mrefy[e];
			double dx[21],dy[21];
			arg_grads(xhat,yhat,dx,dy);
			for(int j=0;j<21;j++) {
				double sum=0.;
				for(int k=0;k<21;k++) { // Loop through reference basis functions
					double val= na[2*e]*(B[3]*dx[k]-B[2]*dy[k]) + 
								na[2*e+1]*(-B[1]*dx[k]+B[0]*dy[k]);
					val*=C_glob[441*tri+21*k+j]/detF;
					sum+=val;
					if(tri==0&&e==0) {
						Cfile << C_glob[441*tri+21*j+k] << " ";
					}
				}
				if(tri==0&&e==0) Cfile << std::endl;

				if(std::abs(sum)<1e-13) sum=0;
				printf("%g ",sum);
			}
			printf("\n\n");
		}

		top+=5; tri++;
	}
	Cfile.close();
}

void mesh::invert_C(int tri,double C_inv[441],double C[441]) {
	// Invert C using Eigen
	for(int i=0;i<21;i++){
		for(int j=0;j<21;j++) {
			C[21*i+j]=C_glob[441*tri+21*i+j];
		}
	}
	Eigen::Map<Eigen::Matrix<double,21,21,Eigen::RowMajor> > C_eig(C);
	Eigen::FullPivLU<Eigen::Matrix<double,21,21,Eigen::RowMajor> > lu(C_eig);
	if (!lu.isInvertible()) {
		printf("Error: Triangle %d change of bases matrix is not invertible.\n",tri);
		exit(1);
	}
	Eigen::Matrix<double,21,21,Eigen::RowMajor> Ce_inv = C_eig.inverse();
	std::memcpy(C_inv, Ce_inv.data(), 441*sizeof(double));
}

/** Computes \hat L(\hat N_l) for a specified reference functional \hat L.
*	\param[in] k=0,1,2 the index of the vertex or the edge.
*	\param[in] mode vertex value/gradient/Hessian or edge-normals
*	\param[in] d: 0=(dx or dxx), 1=(dy or dxy), 2=dyy
*	\param[in] l=0,...,20 the input reference basis function. */
double mesh::hatL(int k,int mode,int d,int l) {
	double refx[3]={0,1,0},refy[3]={0,0,1};
	double ptx = refx[k], pty = refy[k];
	// Vertex-value functionals
	if(mode==0) {
		double phi_ref[21];
		arg_z(ptx,pty,phi_ref);
		return phi_ref[l];
	}
	// Derivatives
	if(mode==1) {
		double phi_refx[21],phi_refy[21];
		arg_grads(ptx,pty,phi_refx,phi_refy);
		if(d==0) { // x-partial derivative
			return phi_refx[l];
		}
		if(d==1) {
			return phi_refy[l];
		}
	}
	// Second derivatives
	if(mode==2) {
		double phi_refxx[21],phi_refxy[21],phi_refyy[21];
		arg_ders(ptx,pty,phi_refxx,phi_refxy,phi_refyy);
		if(d==0) return phi_refxx[l];
		if(d==1) return phi_refxy[l];
		if(d==2) return phi_refyy[l];
	}
	// Edge-normal functionals
	if(mode==3) {
		double mrefx[3]={.5,0,.5}, mrefy[3]={0,.5,.5};
		double nrefx[3]={0,-1,-1/sqrt(2)}, nrefy[3]={1,0,-1/sqrt(2)};
		ptx=mrefx[k]; pty=mrefy[k];
		double phi_refx[21],phi_refy[21];
		arg_grads(ptx,pty,phi_refx,phi_refy);
		return nrefx[k]*phi_refx[l]+nrefy[k]*phi_refy[l];
	}
	printf("Mode unknown.\n"); return 0.;
}

/** Map a point (xhat,yhat) on the reference element to an arbitrary triangle 
	under the affine reference mapping. */
void mesh::khat2k(double B[4],double x1,double y1,double xhat,double yhat,double &x,double &y) {
	x = xhat*B[0] + yhat*B[1] + x1;
	y = xhat*B[2] + yhat*B[3] + y1;
}

/** Builds the refinement of the mesh into np^2 sub-triangles per triangle
 * (see struct refinement), storing it in ref. Works for any triangle mesh
 * whose triangles are consistently oriented, as in all sheet_gen meshes.
 * The refined topology is built from the triangle table, so no refined mesh
 * file is needed; it depends only on the topology and np, not on positions.
 * Does nothing if a refinement with the current np already exists. */
void mesh::setup_refinement() {
	if(ref!=NULL&&ref->np==np) return;
	delete ref;ref=NULL;
	if(np<1) fatal_error("the number of partitions must be at least 1",1);
	setup_springs();

	refinement *r=new refinement;
	r->np=np;
	const int m=(np-1)*(np-2)/2,nr=n+(np-1)*ns+m*ntri;
	r->n=nr;

	// Store the vertices and edges of each coarse triangle
	r->tv=new int[3*ntri];r->ted=new int[3*ntri];
	int *top=tom,t=0;
	for(int Ti=0;Ti<n;Ti++) for(;top<to[Ti+1];top+=5,t++) {
		int *v=r->tv+3*t,*e=r->ted+3*t;
		v[0]=Ti;v[1]=top[0];v[2]=top[1];
		e[0]=top[2];e[1]=top[4];e[2]=top[3];
	}

	// Local index of each interior point (i,j) of a triangle
	std::vector<int> lidx((np+1)*(np+1),-1);
	for(int j=1,k=0;j<np;j++) for(int i=1;i+j<np;i++) lidx[(np+1)*j+i]=k++;

	// Global index of the point (i,j) of triangle t. A point on coarse edge
	// l=(a,b), a<b, is numbered by its position k counted from a.
	auto gidx=[&](int t,int i,int j) {
		const int *v=r->tv+3*t,*e=r->ted+3*t;
		int l,k;
		if(j==0) {
			if(i==0) return v[0];
			if(i==np) return v[1];
			l=e[0];k=v[0]<v[1]?i:np-i;      // Edge v0-v1, from v0
		} else if(i==0) {
			if(j==np) return v[2];
			l=e[1];k=v[0]<v[2]?j:np-j;      // Edge v0-v2, from v0
		} else if(i+j==np) {
			l=e[2];k=v[1]<v[2]?j:np-j;      // Edge v1-v2, from v1
		} else return n+(np-1)*ns+m*t+lidx[(np+1)*j+i];
		return n+(np-1)*l+k-1;
	};

	// Record where each refined node's value comes from: the coarse vertex
	// itself, or the first triangle found that contains the point
	int *src=r->src=new int[3*nr];
	for(int g=0;g<nr;g++) src[3*g]=-2;
	for(int v=0;v<n;v++) {src[3*v]=-1;src[3*v+1]=v;src[3*v+2]=0;}
	for(t=0;t<ntri;t++) for(int j=0;j<=np;j++) for(int i=0;i+j<=np;i++) {
		int g=gidx(t,i,j);
		if(src[3*g]==-2) {src[3*g]=t;src[3*g+1]=i;src[3*g+2]=j;}
	}
	for(int g=0;g<nr;g++) if(src[3*g]==-2)
		fatal_error("refinement: a mesh edge belongs to no triangle",1);

	// List the sub-triangles. Each has the orientation of its coarse
	// triangle: "up" (i,j),(i+1,j),(i,j+1) and "down"
	// (i+1,j),(i+1,j+1),(i,j+1).
	const int nst=np*np*ntri;
	int *st=new int[3*nst],*stp=st;
	for(t=0;t<ntri;t++) for(int j=0;j<np;j++) for(int i=0;i+j<np;i++) {
		*(stp++)=gidx(t,i,j);*(stp++)=gidx(t,i+1,j);*(stp++)=gidx(t,i,j+1);
		if(i+j<np-1) {
			*(stp++)=gidx(t,i+1,j);*(stp++)=gidx(t,i+1,j+1);
			*(stp++)=gidx(t,i,j+1);
		}
	}

	// For each node p, store the pair (q,r) for each sub-triangle (p,q,r)
	// around it, in compressed row form
	int *off=new int[nr+1];
	for(int g=0;g<=nr;g++) off[g]=0;
	for(int k=0;k<3*nst;k++) off[st[k]+1]++;
	for(int g=0;g<nr;g++) off[g+1]+=off[g];
	int *pr=new int[2*off[nr]],*fill=new int[nr];
	for(int g=0;g<nr;g++) fill[g]=off[g];
	for(int s=0;s<nst;s++) {
		int *c=st+3*s;
		for(int k=0;k<3;k++) {
			int *p=pr+2*(fill[c[k]]++);
			p[0]=c[(k+1)%3];p[1]=c[(k+2)%3];
		}
	}

	// Chain the pairs into an anticlockwise neighbor list for each node. A
	// boundary node has one q that is no pair's r: start there and set bflag.
	// Otherwise start anywhere.
	r->ncn=new unsigned int[nr];
	std::vector<int> nb;nb.reserve(2*off[nr]);
	for(int g=0;g<nr;g++) {
		int *p0=pr+2*off[g],d=off[g+1]-off[g],start=-1,nstart=0;
		for(int a=0;a<d;a++) {
			bool is_r=false;
			for(int b=0;b<d;b++) if(p0[2*b+1]==p0[2*a]) {is_r=true;break;}
			if(!is_r) {start=p0[2*a];nstart++;}
		}
		if(nstart>1) fatal_error("refinement: a node has more than one boundary gap",1);
		bool bnd=nstart==1;
		if(!bnd) start=p0[0];
		int cur=start;
		nb.push_back(cur);
		for(int s=0;s<d;s++) {
			int a=0;
			while(a<d&&p0[2*a]!=cur) a++;
			if(a==d) fatal_error("refinement: can't chain the neighbors of a node",1);
			cur=p0[2*a+1];
			if(!bnd&&s==d-1) {
				if(cur!=start) fatal_error("refinement: neighbors of an interior node don't close",1);
			} else nb.push_back(cur);
		}
		r->ncn[g]=bnd?(d+1)|bflag:d;
	}
	r->nc=int(nb.size());
	if(r->nc!=2*(np*ns+3*ntri*np*(np-1)/2))
		fatal_error("refinement: wrong number of refined connections",1);
	r->edm=new int[r->nc];
	for(int k=0;k<r->nc;k++) r->edm[k]=nb[k];

	delete [] fill;delete [] pr;delete [] off;delete [] st;
	ref=r;
}

/** Computes the (x,y,w) values at the nodes of the refined mesh, using the
 * Argyris interpolant on each coarse triangle (the coarse vertices take
 * their w directly). Builds the refinement and the FEM tables (setup_fem())
 * if they have not been built.
 * \param[in] in the Argyris DOFs to evaluate (e.g. pts, or an interpolated
 *               dense-output state).
 * \param[out] dvals the (x,y,w) values, 3 per refined node (ref->n of them). */
void mesh::eval_refinement(const double *in,double *dvals) {
	setup_refinement();
	if(!fem_built) setup_fem();
	for(int g=0;g<ref->n;g++) {
		int *s=ref->src+3*g;
		double *d=dvals+3*g;
		if(*s==-1) {
			int v=s[1];
			d[0]=xyz[3*v];d[1]=xyz[3*v+1];d[2]=in[6*v];
		} else calculate_q(in,ref->tv+3*s[0],ref->ted+3*s[0],s[0],s[1],s[2],d[0],d[1],d[2]);
	}
}

/** Creates the refined mesh, with np^2 sub-triangles per triangle, as a new
 * mesh whose node heights w are the Argyris interpolant of the given DOFs.
 * Only w is set on the refined mesh (its other DOFs are zero), so it is for
 * drawing, not for simulation. The caller must delete it.
 * \param[in] in the Argyris DOFs to evaluate.
 * \return A pointer to the new mesh. */
mesh* mesh::refined_mesh(const double *in) {
	setup_refinement();
	double *rxyz=new double[3*ref->n];
	eval_refinement(in,rxyz);
	unsigned int *rncn=new unsigned int[ref->n];
	int *redm=new int[ref->nc];
	memcpy(rncn,ref->ncn,ref->n*sizeof(unsigned int));
	memcpy(redm,ref->edm,ref->nc*sizeof(int));
	return new mesh(*this,ref->n,ref->nc,rncn,redm,rxyz);
}

/** Draws the mesh for Gnuplot with each edge drawn through np-1 extra points
 * from the Argyris interpolant, so that the edges bend. */
void mesh::draw_mesh_gnuplot_curvy(FILE *fp) {
	// Set up tables to be able to access eo[], used in edge_lookup()
	setup_springs();
	// Build the change-of-basis FEM matrix, used to calculate the solution at new points
	setup_fem();

	double **edp_vals=new double*[(np-1)*ns]; // Pointers to new (x,y,z) points
	double *ed_vals=new double[3*(np-1)*ns]; // Memory for new points
	// Calculate the solution at each new edge point
	interpolate(edp_vals,ed_vals);

	int i,j,*edp=edm,*edp2,l,idx,p;
	double *pt;

    for(i=0;i<n;i++) {
        while(edp<ed[i+1]) {
            // If this edge hasn't been marked, then trace a path starting from
            // this edge
			if((*edp&bflag)==0) {
                // Mark and print this edge
                j=edge_mark(i,edp); 
				if(i>j) {printf("Error: i>j.\n"); exit(1);}
				
				// Write the generating node
				fprintf(fp,"%g %g %g\n",xyz[3*i],xyz[3*i+1],pts[6*i]);
				
				// Select the points on this edge
				l=edge_lookup(i,j);
				for(int k=0;k<np-1;k++) {
					idx=(np-1)*l+k; // Global indexing of new points
					pt=edp_vals[idx];
					// Write the new points
					fprintf(fp,"%g %g %g\n",pt[0],pt[1],pt[2]);
				}
				// Write the connecting node
                fprintf(fp,"%g %g %g\n",xyz[3*j],xyz[3*j+1],pts[6*j]);

                // Follow and print as many unmarked edges as possible
                while(find_unmarked(j,edp2)) {
					p=j;
                    j=edge_mark(j,edp2);
					if(p>j) { // Keep contiguous ordering of new points
						// Get the index of the current edge
						l=edge_lookup(p,j);
						for(int k=np-2;k>=0;k--) {
							idx=(np-1)*l+k;
							pt=edp_vals[idx];
							fprintf(fp,"%g %g %g\n",pt[0],pt[1],pt[2]);
						}
					}
					else {
						l=edge_lookup(p,j);
						for(int k=0;k<np-1;k++){
							idx=(np-1)*l+k;
							pt=edp_vals[idx];
							fprintf(fp,"%g %g %g\n",pt[0],pt[1],pt[2]);
						}
					}
                    fprintf(fp,"%g %g %g\n",xyz[3*j],xyz[3*j+1],pts[6*j]);
                }
                fputs("\n\n",fp);
			}
            edp++;
        }
    }

    // Clear the markers
    for(edp=edm;edp<edm+nc;) *(edp++)&=~bflag;

	delete[] edp_vals; delete[] ed_vals;
}
/** Solves for the solution values at the new edge points. */
void mesh::interpolate(double **edp_vals,double *ed_vals) {
	int *new_pts=new int[3*(np-1)]; // Contiguous storage of new points on one triangle

	int *top=tom,tri=0;
	for (int Ti=0;Ti<n;Ti++)
		while (top<to[Ti+1]) {
			// Get physical triangle global indexing
			int v[3]={ Ti,*top,top[1] },
				ed[3]={ top[2],top[4],top[3] };
			
			int l1=edge_lookup(v[0],v[1]),
				l2=edge_lookup(v[1],v[2]),
				l3=edge_lookup(v[2],v[0]);

			for (int k=0;k<np-1;k++) { 
				new_pts[k]=(np-1)*l1+k; // First edge
				if(v[1]>v[2]) new_pts[2*(np-1)-1-k]=(np-1)*l2+k; // Second edge
				else new_pts[np-1+k]=(np-1)*l2+k; 
				if(v[2]>v[0]) new_pts[3*(np-1)-1-k]=(np-1)*l3+k; // Third edge
				else new_pts[2*(np-1)+k]=(np-1)*l3+k;
			}
			triangle_interpolate(new_pts,tri,v,ed,edp_vals,ed_vals);
			
			top+=5; tri++;
		}
	delete[] new_pts;
}

/** Calculates the curvy solution at each new point along
	the edges of a given triangle.
*	\param[in] new_pts an array of global indices for each new point,
				based on the indices of the edges.
*	\param[in] tri the current triangle.
*	\param[in] v the vertices' indices.
*	\param[in] ed the edges' indices.
*/
void mesh::triangle_interpolate(int* new_pts,int tri,int v[3],int ed[3],double **edp_vals,double *ed_vals) {
	// Traverse the edges of the triangle
	int i,j;
	// Bottom edge
	j=0;
	for (i=1;i<np;i++) {
		// Point to the correct place
		edp_vals[*new_pts]=ed_vals + 3*(*new_pts);
		fill_ed_vals(edp_vals[*new_pts],tri,v,ed,i,j);
		new_pts++;
	}
	// Hypotenuse (of the reference triangle)
	for (i=np-1,j=1;j<np;j++,i--) {
		edp_vals[*new_pts]=ed_vals + 3*(*new_pts);
		fill_ed_vals(edp_vals[*new_pts],tri,v,ed,i,j);
		new_pts++;
	}
	// Left edge
	i=0;
	for (j=np-1;j>0;j--)  {
		edp_vals[*new_pts]=ed_vals + 3*(*new_pts);
		fill_ed_vals(edp_vals[*new_pts],tri,v,ed,i,j);
		new_pts++;
	}
}

/** Calculates (x,y,z) values of the solution using Argyris basis functions 
*	and inserts them into the ed_vals[] array at a specified location.
*	\param[in] tri the current triangle.
*	\param[in] v the vertices of the current triangle.
*	\param[in] ed the edges of the current triangle.
*	\param[in] i,j the local indexing of the specified point on the reference triangle.
*	\return pt the (x,y,z) values.
*/
void mesh::fill_ed_vals(double *pt,int tri,int v[3],int ed[3],int i,int j) {
	double x,y,z;
	// Calculate the solution at the new point
	calculate_q(pts,v,ed,tri,i,j,x,y,z);
	pt[0]=x; pt[1]=y; pt[2]=z;
}

/** Uses Argyris basis functions to calculate the solution 
*	at some point on a triangle. 
*	\param[in] in the Argyris DOFs to evaluate (e.g. pts, or an interpolated
*				dense-output state).
*	\param[in] v the vertices of the triangle.
*	\param[in] ed the edges of the triangle.
*	\param[in] tri the current triangle.
*	\param[in] i,j the local indexing of the specified point on the triangle.
*	\return (physx,physy,soln) the (x,y,z) values of the solution. */
void mesh::calculate_q(const double *in,int v[3],int ed[3],int tri,int i, int j,
						double &physx,double &physy,double &soln) {
	int argv[21];
	get_argv(argv, v, ed);
	
	double  *v1=xyz+3*v[0], x1=*v1, y1=v1[1],
			*v2=xyz+3*v[1], x2=*v2, y2=v2[1],
			*v3=xyz+3*v[2], x3=*v3, y3=v3[1];
	double B[4]={ x2-x1,x3-x1,y2-y1,y3-y1 };
	double detF = B[0]*B[3] - B[2]*B[1];
	// The (x,y) coordinates on the physical triangle
	/*physx = ((np-i-j)*x1 + i*x2 + j*x3)/np;
	physy = ((np-i-j)*y1 + i*y2 + j*y3)/np;*/
	physx = (B[0]*i+B[1]*j)/np + x1;
	physy = (B[2]*i+B[3]*j)/np + y1;
	// Transform the physical coordinates to reference
	double refx,refy;
	k2khat(B,detF,x1,y1,refx,refy,physx,physy);
	
	// Evaluate the reference Argyris basis functions at the calculated point
	double phi_ref[21];
	arg_z(refx,refy,phi_ref);

	// Use the correct global normal directions. The local normals must be
	// the ones from tri_geo(), which buildC() and the matrix assembly use.
	// (nhat2n() gives the same normals on an anticlockwise triangle but the
	// opposite ones on a clockwise triangle, such as in a disloc mesh.)
	double vb[6],l[3],na[6];
	tri_geo(v,vb,l,na);
	
	float signs[21];
	for (int i=0;i<18;i++) signs[i]=1;
	for (int i=0;i<3;i++) {
		signs[18+i] = na[2*i]*normals[2*ed[i]]+na[2*i+1]*normals[2*ed[i]+1];
	}

	// Compute the solution value at the specified point 
	//		using the physical basis functions and the solution info at 
	//		the Argyris DOFs
	soln = 0.;
	double phys_phi;
	for (int k=0;k<21;k++) {
		// Map the basis function back to the physical triangle
		 phys_phi = signs[k]*phys_phi_eval(tri,k,phi_ref);
		soln += in[argv[k]]*phys_phi;
	}
}

/** Evaluates one of the physical basis functions at a given point. 
*	\param[in] tri the physical triangle we're dealing with.
*	\param[in] phi[21] the 21 Argyris basis functions evaluated at a point on 
*				the reference triangle.
*	\param[in] j the index of the basis function, from 0-20 */
double mesh::phys_phi_eval(int tri,int j,double phi[21]) {
	double out = 0.;
	for (int a=0;a<21;a++) {
		out += C_glob[441*tri+21*a+j]*phi[a];
	}
	return out;
}

/** Maps a point on an arbitrary triangle to the reference element under
	the affine reference mapping. */
void mesh::k2khat(double B[4],double detF,double x1,double y1,
			double &xhat,double &yhat,double x,double y) {
	double	diffx = x - x1, diffy = y - y1;
	xhat = ( diffx*B[3] - diffy*B[1] )/detF;
	yhat = ( -diffx*B[2] + diffy*B[0] )/detF;
}

/** Maps a normal vector of an edge of the reference element to an edge-normal on 
	an arbitrary triangle. */
void mesh::nhat2n(double B[4],double detF,double nhatx,double nhaty,double &nx,double &ny) {
	nx=(B[3]*nhatx-B[2]*nhaty)/detF;
	ny=(-B[1]*nhatx+B[0]*nhaty)/detF;
	double norm=sqrt(nx*nx+ny*ny);
	nx/=norm; ny/=norm;
}