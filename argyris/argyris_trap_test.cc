#include <cstdio>
#include <cstdlib>
#include <omp.h>

#include "mesh.hh"

int main() {
	// Set parameters
	bool fix_boundary=true;
	// Mesh: hexagonal topology if hex, else the 4-8 mesh.
	// For hex, keep ny odd: odd rows have one extra node, so only then is the
	// node centroid (used by centralize) the center of the sheet, which
	// clamped_bump assumes. Also keep nx >= ny: sheet_gen rec swaps them
	// otherwise, and the file name below would not match.
	bool hex=true;
	float s=.8; int nx=7, ny=7;
	char buf[50], buf1[50];
	bool r_all_dofs=false, wr_all_dofs=true; // wr_all_dofs: also save pts_Argyris.N per frame
	const double K=.05,drag=.02,kb=.001;
	printf("The side length of the coarse mesh is set to %f; %s mesh with %d x %d nodes.\n",
			s,hex?"hexagonal":"rec48",nx,ny);

	// Create mesh
	mesh_param par(K,drag,kb,false,fix_boundary,r_all_dofs,wr_all_dofs,s);
	if(hex) {
		sprintf(buf,"./sheet_gen rec %f %d %d",s,nx,ny);
		sprintf(buf1,"sheet_%g_%dx%d.bin",s,nx,ny);
	} else {
		sprintf(buf,"./sheet_gen rec48 %f %d %d",s,nx,ny);
		sprintf(buf1,"sh48_%dx%d.bin",nx,ny);
	}
	std::system(buf);
	mesh_trap mp(par,buf1);

    mp.implicit=true; 

	// Centralize and scale the mesh
	double wx, wy, wz;
	mp.centralize(wx, wy, wz);

	// Setup the output directory and allocate memory for integrator.
	// Build FEM matrices.
	mp.setup_output_dir("trap_test.odr");
	double start_time = omp_get_wtime();
	mp.setup_springs(); mp.setup_fem(); mp.build_matrices();
	printf("Mass matrix and stiffness matrix setup time: %g seconds\n",omp_get_wtime()-start_time);

	// Apply perturbation in z-direction
	mp.clamped_bump(-2); // Smooth bump compatible with the clamped BCs
	//mp.mesh_print_last_step(); // Switch on/off to observe initial displacement

	// Solve!
    printf("Before solve happens, Adof2=%d.\n",mp.Adof2);
    double t=50; int steps=150;
    printf("The fixed timestep is equal to %g.\n",t/steps);
    mp.solve_fixed_linear(t,steps,true); 

	printf("Elapsed solution time: %g seconds\n",omp_get_wtime() - start_time);
}