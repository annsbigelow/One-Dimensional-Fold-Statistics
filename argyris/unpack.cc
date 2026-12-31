#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "mesh.hh"

int main(int argc,char **argv) {
    // Check for the correct number of command-line arguments
    if(argc<6||argc>7) {
        fputs("Syntax: ./unpack <mode> <directory> <frame> <output_filename> <partitions> <read mode>\n"
              "        ./unpack <mode> <input_filename> <output_filename> <partitions> <read mode>\n\n"
			  "Partitions: the number of sub-intervals per triangle edge (np). If np>1,\n"
			  "            each triangle is split into np^2 sub-triangles whose heights come\n"
			  "            from the Argyris interpolant, and the chosen mode draws that\n"
			  "            refined mesh (bendy triangles). In \"cur\" mode, np-1 points\n"
			  "            are added along each edge instead. Use 1 for no refinement.\n\n"
			  "Read mode: (1/0) whether the input file includes all Argyris DOFs (in a\n"
			  "           directory: 1 reads pts_Argyris.N, 0 reads pts.N). Bendy\n"
			  "           triangles need them: with 0, the derivative DOFs are taken as zero.\n\n"
              "Mode: \"msh\" for POV-Ray mesh (with normals)\n"
              "      \"mtr\" for POV-Ray mesh (with flat triangles, no normals)\n"
              "      \"gnu\" for Gnuplot mesh\n"
              "      \"cyl\" for POV-Ray cylinders\n"
              "      \"sph\" for POV-Ray spheres\n"
              "      \"txt\" for plain text vertices\n"
              "      \"edg\" for plain text edge table\n"
			  "      \"cur\" for Gnuplot mesh with curved edges via extra edge points\n"
			  "      \"del\" for refined Gnuplot mesh (the same as \"gnu\")\n\n"
              "If the output filename is \"-\" then the data will be written to standard\n"
              "output\n",stderr);
        return 1;
    }

    // Find output mode
    int mode,fnum,np;
    if(strcmp(argv[1],"msh")==0) mode=0;
    else if(strcmp(argv[1],"mtr")==0) mode=1;
    else if(strcmp(argv[1],"gnu")==0) mode=2;
    else if(strcmp(argv[1],"cyl")==0) mode=3;
    else if(strcmp(argv[1],"sph")==0) mode=4;
    else if(strcmp(argv[1],"txt")==0) mode=5;
    else if(strcmp(argv[1],"edg")==0) mode=6;
	else if(strcmp(argv[1],"cur")==0) mode=7;
	else if(strcmp(argv[1],"del")==0) mode=8;
    else {
        fprintf(stderr,"Mode type \"%s\" not known\n",argv[1]);
        return 1;
    }
	
    // Read in the mesh
	const bool r_all_dofs=atoi(argv[argc-1]);
	const double K=.05,drag=.02;
	float sed=.5;
    mesh_param par(K,drag,false,r_all_dofs,false,sed);
    mesh *mp;
	np=atoi(argv[argc-2]);
    if(argc==7) {
        // If the are five command line arguments, then look for mesh
        // information and topology separately in an output directory. First,
        // check the frame number is sensible.
        fnum=atoi(argv[3]);
        if(fnum<0||fnum>16777216) {
            fputs("Frame number out of range\n",stderr);
            return 1;
        }

        // Assemble input filenames and read in the data
        size_t l=strlen(argv[2])+16;
        char *f_topo=new char[2*l],*f_pts=f_topo+l;
        sprintf(f_topo,"%s/topo",argv[2]);
        if(r_all_dofs) sprintf(f_pts,"%s/pts_Argyris.%d",argv[2],fnum);
		else sprintf(f_pts,"%s/pts.%d",argv[2],fnum);
        mp=new mesh(par,f_topo,f_pts);
        // Free the dynamically allocated memory
        delete [] f_topo;
    } else mp=new mesh(par,argv[2]);
	
    // Output the relevant data, checking for when the output filename is "-"
    // to signal that the data should be sent to standard output
    bool std=strcmp(argv[argc-3],"-")==0;
    FILE *fp=std?stdout:safe_fopen(argv[argc-3],"w");
	mp->np=np;

    // Replace the mesh by its refinement, except in "cur" mode, which uses np
    // for its edge points
    if(np>1&&mode!=7) {
        if(!r_all_dofs) {
            bool flat=true;
            for(int i=0;i<mp->n;i++) if(mp->pts[6*i]!=0) {flat=false;break;}
            if(!flat) fputs("unpack: warning: refining without the derivative DOFs (read mode 0),\n"
                            "       so they are taken as zero and the bends are not physical\n",stderr);
        }
        mesh *mr=mp->refined_mesh(mp->pts);
        delete mp;
        mp=mr;
    }
    switch(mode) {
        case 0: mp->draw_mesh_pov(fp);break;
        case 1: mp->draw_mesh_pov(fp,false);break;
        case 2: mp->draw_mesh_gnuplot(fp);break;
        case 3: mp->draw_cylinders_pov(fp);break;
        case 4: mp->draw_nodes_pov(fp);break;
        case 5: mp->draw_nodes(fp);break;
        case 6: mp->edge_diagnostic(fp);break;
		case 7: mp->draw_mesh_gnuplot_curvy(fp);break;
		case 8: mp->draw_mesh_gnuplot(fp);break;
    }
    if(!std) fclose(fp);
    else fflush(stdout);

    // Free the dynamically allocated mesh memory
    delete mp;
}
