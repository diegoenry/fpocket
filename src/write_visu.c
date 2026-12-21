#include "../headers/write_visu.h"
/*
 * Copyright <2012> <Vincent Le Guilloux,Peter Schmidtke, Pierre Tuffery>
 * Copyright <2013-2018> <Peter Schmidtke, Vincent Le Guilloux>

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

 */
/*

## GENERAL INFORMATION
##
## FILE 					write_visu.c
## AUTHORS					P. Schmidtke and V. Le Guilloux
## LAST MODIFIED			02-12-08
##
## SPECIFICATIONS
##
##		Write output script to launch visualization of fpocket output using
##		pymol and VMD.
##
## MODIFICATIONS HISTORY
##
##  01-12-12    (p)  Integrating modifications to VMD visualization as contributed by Chris MacDermaid
##  02-12-08    (v)  Comments UTD
##  29-11-08    (p)  Enhanced VMD output, corrected bug in pymol output
##  20-11-08    (p)  Just got rid of a memory issue (fflush after fclose) 
##	01-04-08	(v)  Added template for comments and creation of history
##	01-01-08	(vp) Created (random date...)
##	
## TODO or SUGGESTIONS
##
## (v) Handle system command failure
##
*/

/**
   ## FUNCTION: 
	write_visualization
  
   ## SPECIFICATION: 
	Write visualization scripts for VMD and PyMol
  
   ## PARAMETERS:
	@ char *pdb_name     : pdb code
	@ char *pdb_out_name : name of the pdb output file
  
   ## RETURN: void
  
*/

extern char write_mode[10];

/**
   ## FUNCTION:
	visu_name_quoting

   ## SPECIFICATION:
	Tell how the name of a structure can be written in the sh, Tcl and PyMOL
	scripts. Letters, digits, '_', '.' and '-' need no quotes. Quotes cannot
	carry: ' (sh), { } \ (Tcl), " \ (Python string of the .pml), control
	characters, a leading '-' (vmd and pymol read it as an option), and what
	PyMOL changes in the name of a file or of its script whatever the quotes:
	it expands '$' and a leading '~', cuts at ';' and drops a leading space.

   ## PARAMETERS:
	@ const char *name : name of the structure, without its path

   ## RETURN:
	0 if the name is written as it is, 1 if it has to be quoted, -1 if it
	cannot be quoted (write_visualization writes no script then)

*/
static int visu_name_quoting(const char *name)
{
	int quote = 0;
	const char *c;

	if (name[0] == '-' || name[0] == '~' || name[0] == ' ')
		return -1;
	for (c = name; *c; c++)
	{
		if ((unsigned char)*c < 32 || *c == 127 || strchr("'{}\\\"$;", *c))
			return -1;
		if (!isalnum((unsigned char)*c) && !strchr("_.-", *c))
			quote = 1;
	}
	return quote;
}

void write_visualization(char *pdb_name, char *pdb_out_name)
{
	const char *name = strrchr(pdb_name, '/');

	name = name ? name + 1 : pdb_name;
	if(visu_name_quoting(name) < 0){
	fprintf(stderr, "! Warning: VMD and PyMOL scripts not written: the name %s has a character that cannot be written safely in them.\n", name);
	return;
	}

	if(write_mode[0] == 'p' || write_mode[0] == 'b'){
	write_vmd(pdb_name, pdb_out_name);
	write_pymol(pdb_name, pdb_out_name);
	}

	if(write_mode[0] == 'm' || write_mode[0] == 'b'){
	const char *ext_cif = ".cif";
	remove_ext(pdb_out_name); 
	strcat(pdb_out_name,ext_cif); /*put the .cif file extension*/
	
	write_vmd_mmcif(pdb_name, pdb_out_name);
	write_pymol_mmcif(pdb_name, pdb_out_name);
	}
}

/**
   ## FUNCTION: 
	write_vmd
  
   ## SPECIFICATION: 
	Write visualization script for VMD
  
   ## PARAMETERS:
	@ char *pdb_name : pdb code
	@ char *pdb_out_name : name of the pdb output file
  
   ## RETURN: void
  
*/

void write_vmd(char *pdb_name, char *pdb_out_name)
{
	/* pdb_name and the longest suffix it gets here, "_cif_PYMOL.sh" */
	char fout[strlen(pdb_name) + 20];
	char fout2[strlen(pdb_name) + 20];
	char sys_cmd[250] = "";
	char c_tmp[strlen(pdb_name) + 1];
	int status;

	strcpy(c_tmp, pdb_name);
	remove_path(c_tmp);
	int quote = visu_name_quoting(c_tmp);
	const char *sq = quote ? "'" : "", *lb = quote ? "{" : "", *rb = quote ? "}" : "";
	FILE *f, *f_tcl;
	sprintf(fout, "%s_VMD.sh", pdb_name);
	f = fopen(fout, "w");
	if (f)
	{
		sprintf(fout2, "%s.tcl", pdb_name);

		f_tcl = fopen(fout2, "w");
		if (f_tcl)
		{
			/* Write bash script for visualization using VMD */
			fprintf(f, "#!/bin/bash\nvmd %s%s%s -e %s%s.tcl%s\n", sq, pdb_out_name, sq, sq, c_tmp, sq);
			fflush(f);
			fclose(f);

			/* Make tcl script executable, and Write tcl script */
			status = m_make_executable(fout);

			fprintf(f_tcl, "proc highlighting { colorId representation id selection } {\n");
			fprintf(f_tcl, "   puts \"highlighting $id\"\n");
			fprintf(f_tcl, "   mol representation $representation\n");
			fprintf(f_tcl, "   mol material \"Diffuse\" \n ");
			fprintf(f_tcl, "   mol color $colorId\n");
			fprintf(f_tcl, "   mol selection $selection\n");
			fprintf(f_tcl, "   mol addrep $id\n}\n\n");

			fprintf(f_tcl, "set id [mol new %s%s_out.pdb%s type pdb]\n", lb, c_tmp, rb);
			fprintf(f_tcl, "mol delrep top $id\n");

			fprintf(f_tcl, "highlighting Name \"Lines\" $id \"protein\"\n");
			fprintf(f_tcl, "highlighting Name \"Licorice\" $id \"not protein and not resname STP\"\n");
			fprintf(f_tcl, "highlighting Element \"NewCartoon\" $id \"protein\"\n");
			fprintf(f_tcl, "highlighting \"ColorID 7\" \"VdW 0.4\" $id \"protein and occupancy>0.95\"\n");

			//fprintf(f_tcl,"mol new \"../%s.pdb\"\n",c_tmp);
			fprintf(f_tcl, "set id [mol new %s%s_pockets.pqr%s type pqr]\n\
                        mol selection \"all\" \n \
                        mol material \"Glass3\" \n \
                        mol delrep top $id \n \
                        mol representation \"QuickSurf 0.3\" \n \
                        mol color ResId $id \n \
                        mol addrep $id \n",
					lb, c_tmp, rb);
			fprintf(f_tcl, "highlighting Index \"Points 1\" $id \"resname STP\"\n");
			fprintf(f_tcl, "display rendermode GLSL\n");
			fclose(f_tcl);
		}
		else
		{
			fprintf(stderr, "! The file %s could not be opened!\n", fout2);
		}
	}
	else
	{
		fprintf(stderr, "! The file %s could not be opened!\n", fout);
	}
}

void write_vmd_mmcif(char *pdb_name, char *pdb_out_name)
{
	/* pdb_name and the longest suffix it gets here, "_cif_PYMOL.sh" */
	char fout[strlen(pdb_name) + 20];
	char fout2[strlen(pdb_name) + 20];
	char sys_cmd[250] = "";
	char c_tmp[strlen(pdb_name) + 1];
	int status;

	strcpy(c_tmp, pdb_name);	
	remove_path(c_tmp);
	int quote = visu_name_quoting(c_tmp);
	const char *sq = quote ? "'" : "", *lb = quote ? "{" : "", *rb = quote ? "}" : "";
	FILE *f, *f_tcl;
	sprintf(fout, "%s_cif_VMD.sh", pdb_name);
	f = fopen(fout, "w");
	if (f)
	{
		sprintf(fout2, "%s_cif.tcl", pdb_name);

		f_tcl = fopen(fout2, "w");
		if (f_tcl)
		{
			
			/* Write bash script for visualization using VMD */
			fprintf(f, "#!/bin/bash\nvmd %s%s%s -e %s%s_cif.tcl%s\n", sq, pdb_out_name, sq, sq, c_tmp, sq);
			fflush(f);
			fclose(f);

			/* Make tcl script executable, and Write tcl script */
			status = m_make_executable(fout);

			fprintf(f_tcl, "proc highlighting { colorId representation id selection } {\n");
			fprintf(f_tcl, "   puts \"highlighting $id\"\n");
			fprintf(f_tcl, "   mol representation $representation\n");
			fprintf(f_tcl, "   mol material \"Diffuse\" \n ");
			fprintf(f_tcl, "   mol color $colorId\n");
			fprintf(f_tcl, "   mol selection $selection\n");
			fprintf(f_tcl, "   mol addrep $id\n}\n\n");

			fprintf(f_tcl, "set id [mol new %s%s_out.cif%s type pdbx]\n", lb, c_tmp, rb);
			fprintf(f_tcl, "mol delrep top $id\n");

			fprintf(f_tcl, "highlighting Name \"Lines\" $id \"protein\"\n");
			fprintf(f_tcl, "highlighting Name \"Licorice\" $id \"not protein and not resname STP\"\n");
			fprintf(f_tcl, "highlighting Element \"NewCartoon\" $id \"protein\"\n");
			fprintf(f_tcl, "highlighting \"ColorID 7\" \"VdW 0.4\" $id \"protein and occupancy>0.95\"\n");

			//fprintf(f_tcl,"mol new \"../%s.pdb\"\n",c_tmp);
			fprintf(f_tcl, "set id [mol new %s%s_pockets.pqr%s type pqr]\n\
                        mol selection \"all\" \n \
                        mol material \"Glass3\" \n \
                        mol delrep top $id \n \
                        mol representation \"QuickSurf 0.3\" \n \
                        mol color ResId $id \n \
                        mol addrep $id \n",
					lb, c_tmp, rb);
			fprintf(f_tcl, "highlighting Index \"Points 1\" $id \"resname STP\"\n");
			fprintf(f_tcl, "display rendermode GLSL\n");
			fclose(f_tcl);
		}
		else
		{
			fprintf(stderr, "! The file %s could not be opened!\n", fout2);
		}
	}
	else
	{
		fprintf(stderr, "! The file %s could not be opened!\n", fout);
	}
}

/**
   ## FUNCTION: 
	write_pymol
  
   ## SPECIFICATION: 
	write visualization script for PyMol
  
   ## PARAMETERS:
	@ char *pdb_name     : pdb code
	@ char *pdb_out_name : name of the pdb output file
  
   ## RETURN: void
  
*/
void write_pymol(char *pdb_name, char *pdb_out_name)
{
	/* pdb_name and the longest suffix it gets here, "_cif_PYMOL.sh" */
	char fout[strlen(pdb_name) + 20];
	char fout2[strlen(pdb_name) + 20];
	char sys_cmd[250] = "";
	FILE *f, *f_pml;
	char c_tmp[strlen(pdb_name) + 1];
	int status;

	strcpy(c_tmp, pdb_name);
	remove_path(c_tmp);
	int quote = visu_name_quoting(c_tmp);
	const char *sq = quote ? "'" : "";
	sprintf(fout, "%s_PYMOL.sh", pdb_name);
	f = fopen(fout, "w");
	if (f)
	{
		sprintf(fout2, "%s.pml", pdb_name);
		f_pml = fopen(fout2, "w");
		if (f_pml)
		{
			/* Write bash script for visualization using VMD */
			fprintf(f, "#!/bin/bash\npymol %s%s.pml%s\n", sq, c_tmp, sq);
			fflush(f);
			fclose(f);

			status = m_make_executable(fout);
			/* Write pml script */
			fprintf(f_pml, "from pymol import cmd,stored\n");
			/* PyMOL's load cuts its argument at ( [ and , even inside quotes: a Python string is kept whole */
			fprintf(f_pml, quote ? "cmd.load(\"%s\")\n" : "load %s\n", pdb_out_name);
			fprintf(f_pml, "#select pockets, resn STP\n");
			fprintf(f_pml, "stored.list=[]\n");
			fprintf(f_pml, "cmd.iterate(\"(resn STP)\",\"stored.list.append(resi)\")	#read info about residues STP\n");
			fprintf(f_pml, "#print stored.list\n");
			fprintf(f_pml, "lastSTP=stored.list[-1] if stored.list else 0	#get the index of the last residu\n");
			fprintf(f_pml, "hide lines, resn STP\n\n");
			fprintf(f_pml, "#show spheres, resn STP\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.select(\"pocket\"+str(my_index), \"resn STP and resi \"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.color(my_index+1,\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.show(\"spheres\",\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_scale\",\"0.3\",\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_transparency\",\"0.1\",\"pocket\"+str(my_index))\n");

			fclose(f_pml);
		}
		else
		{
			fprintf(stderr, "! The file %s could not be opened!\n", fout2);
		}
	}
	else
	{
		fprintf(stderr, "! The file %s could not be opened!\n", fout);
	}
}


void write_pymol_mmcif(char *pdb_name, char *pdb_out_name)
{
	/* pdb_name and the longest suffix it gets here, "_cif_PYMOL.sh" */
	char fout[strlen(pdb_name) + 20];
	char fout2[strlen(pdb_name) + 20];
	char sys_cmd[250] = "";
	FILE *f, *f_pml;
	char c_tmp[strlen(pdb_name) + 1];
	int status;

	strcpy(c_tmp, pdb_name);
	remove_path(c_tmp);
	int quote = visu_name_quoting(c_tmp);
	const char *sq = quote ? "'" : "";
	sprintf(fout, "%s_cif_PYMOL.sh", pdb_name);
	f = fopen(fout, "w");
	if (f)
	{
		sprintf(fout2, "%s_cif.pml", pdb_name);
		f_pml = fopen(fout2, "w");
		if (f_pml)
		{
			/* Write bash script for visualization using VMD */
			fprintf(f, "#!/bin/bash\npymol %s%s_cif.pml%s\n", sq, c_tmp, sq);
			fflush(f);
			fclose(f);

			status = m_make_executable(fout);
			/* Write pml script */
			fprintf(f_pml, "from pymol import cmd,stored\n");
			/* PyMOL's load cuts its argument at ( [ and , even inside quotes: a Python string is kept whole */
			fprintf(f_pml, quote ? "cmd.load(\"%s\")\n" : "load %s\n", pdb_out_name);
			fprintf(f_pml, "#select pockets, resn STP\n");
			fprintf(f_pml, "stored.list=[]\n");
			fprintf(f_pml, "cmd.iterate(\"(resn STP)\",\"stored.list.append(resi)\")	#read info about residues STP\n");
			fprintf(f_pml, "#print stored.list\n");
			fprintf(f_pml, "lastSTP=stored.list[-1] if stored.list else 0	#get the index of the last residu\n");
			fprintf(f_pml, "hide lines, resn STP\n\n");
			fprintf(f_pml, "#show spheres, resn STP\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.select(\"pocket\"+str(my_index), \"resn STP and resi \"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.color(my_index+1,\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.show(\"spheres\",\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_scale\",\"0.3\",\"pocket\"+str(my_index))\n");
			fprintf(f_pml, "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_transparency\",\"0.1\",\"pocket\"+str(my_index))\n");

			fclose(f_pml);
		}
		else
		{
			fprintf(stderr, "! The file %s could not be opened!\n", fout2);
		}
	}
	else
	{
		fprintf(stderr, "! The file %s could not be opened!\n", fout);
	}
}