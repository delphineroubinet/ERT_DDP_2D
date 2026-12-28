/*
 * ERTExperiments.cpp
 *
 *  Created on: 2 août 2017
 *      Author: delphineroubinet
 */

#include "ERTExperiments.h"
#include "../Utilitaries/Visualization/VisuStructures.h"
#include "../EPMModel/EPMDefinition.h"

using namespace std;

EPMVisu ERT_Experiments(Parameters param,Domain domain,bool option_matrix_cond_file,pair<int,int>& final_elec_cells){
	// Electrical potential computation
	bool modif_bc=true,option_hydro=false;
	return PotentialComputationEPM(param,domain,final_elec_cells,-1,-1,modif_bc,option_hydro,option_matrix_cond_file);
}

// Return the list of considered electrodes with their index and the indices of the cell on which each electrode is
map<int,pair<double,double> > ReadElectrodesPosition(Parameters param,bool option_matrix_cond_file_st_ferron){
	map<int,pair<double,double> > list_electrode_position;
	string file_name=param.files_param.input_path+param.files_param.file_name_electrode_position;
	ifstream fichier(file_name.c_str());
	if (fichier.is_open()){
		int i,j;
		double x,z;
		if (option_matrix_cond_file_st_ferron){
			while (!fichier.eof()){
				fichier >> i >> x >> z >> j;
				list_electrode_position[i]=make_pair(x+4,z-634);
			}
		}
		else{
			while (!fichier.eof()){
				fichier >> i >> x >> z;
				list_electrode_position[i]=make_pair(x,z-EPSILON);
			}
		}
	}
	else{cout << "WARNING in ReadElectrodesPosition: file not found" << endl;}
	return list_electrode_position;
}
