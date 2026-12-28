/*
 * Parameters.cpp
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#include "Parameters.h"
#include "../Utilitaries/Constantes.h"
#include <iostream>

using namespace std;


/*******************************/
/* Functions for DDPParameters */
/*******************************/
DiscretizationParameters::DiscretizationParameters(int Nx_,int Ny_){Nx=Nx_;Ny=Ny_;}	// for steady-state simulations
double DiscretizationParameters::ReturnDeltax(double Lx){
	return Lx/Nx;
}
double DiscretizationParameters::ReturnDeltay(double Ly){
	return Ly/Ny;
}

/********************************/
/* Functions for SimuParameters */
/********************************/
SimuParameters::SimuParameters(){nb_angle_step=0;}
SimuParameters::SimuParameters(string file_name,string file_name_bc){
	nb_angle_step=0;
	ifstream fichier(file_name.c_str());
	if (fichier.is_open()){
		fichier >> this->simu_option;
		if (simu_option==POTENTIAL_COMPUTATION||simu_option==CONDUCTIVITY_PLOT||simu_option==ARCHIE_DDP_PARALLEL||
				simu_option==ARCHIE_DDP_COMPLEX||simu_option==ELECTRICAL_CURRENT||simu_option==ERT_EXPERIMENT||simu_option==ERT_EXPERIMENT_TEST1||simu_option==ERT_EXPERIMENT_TEST2){
			fichier >> model_option;
			if (model_option==DDP){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				DDP_param=DiscretizationParameters(Nx,Ny);
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
			else if (model_option==EPM||model_option==EPMDFN){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
			SourceTermsDef source_terms_def_;
			bc_map=ReadBoundaryConditions(file_name_bc,source_terms_def_);
			source_terms=source_terms_def_;
		}
		else if (simu_option==POTENTIAL_STUDY){
			fichier >> model_option;
			if (model_option==EPMDFN){
				int Nx,Ny,nb_div,nb_seed;
				fichier >> Nx;
				fichier >> Ny;
				fichier >> nb_div;
				fichier >> nb_seed;
				EPM_param=DiscretizationParameters(Nx,Ny);
				DDP_param=DiscretizationParameters(Nx,Ny);
				DDP_param.nb_div=nb_div;
				DDP_param.nb_seed=nb_seed;
			}
			else{cout << "WARNING in SimuParameters (Parameters.cpp): simu_option not defined" << endl;}
			SourceTermsDef source_terms_def_;
			bc_map=ReadBoundaryConditions(file_name_bc,source_terms_def_);
			source_terms=source_terms_def_;
		}
		else if (simu_option==PERMEABILITY_ELLIPSE){
			fichier >> model_option;
			fichier >> nb_angle_step;
			if (model_option==DDP){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				DDP_param=DiscretizationParameters(Nx,Ny);
			}
			else if (model_option==EPM){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
		}
		else if (simu_option==EXCHANGE_STUDY){
			int Nx,Ny;
			fichier >> model_option;
			if (model_option==EPMDFN){
				fichier >> Nx;
				fichier >> Ny;
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
			else if (model_option==DDP){
				int nb_div,nb_seed;
				fichier >> Nx;
				fichier >> Ny;
				fichier >> nb_seed;
				DDP_param=DiscretizationParameters(Nx,Ny);
				DDP_param.nb_seed=nb_seed;
			}
			else{cout << "WARNING in SimuParameters (Parameters.cpp): simu_option not defined" << endl;}
			SourceTermsDef source_terms_def_;
			bc_map=ReadBoundaryConditions(file_name_bc,source_terms_def_);
			source_terms=source_terms_def_;
		}
		else if (simu_option==SP0){
			fichier >> model_option;
			if (model_option==DDP){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				DDP_param=DiscretizationParameters(Nx,Ny);
				//if (simu_option==HYDRO_STUDY2){fichier >> nb_angle_step;}
			}
			else if (model_option==EPM){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
			else if (model_option!=DFN){cout << "WARNING in SimuParameters (Parameters.cpp): simu_option not defined" << endl;}
			SourceTermsDef source_terms_def_;
			bc_map=ReadBoundaryConditions(file_name_bc,source_terms_def_);
			source_terms=source_terms_def_;
		}
		else if (simu_option==SP1||simu_option==SP2){
			fichier >> model_option;
			if (model_option==DDP){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				DDP_param=DiscretizationParameters(Nx,Ny);
				fichier >> nb_angle_step;
			}
			else if (model_option==EPM){
				int Nx,Ny;
				fichier >> Nx;
				fichier >> Ny;
				EPM_param=DiscretizationParameters(Nx,Ny);
			}
			else if (model_option!=DFN){cout << "WARNING in SimuParameters (Parameters.cpp): simu_option not defined" << endl;}
			SourceTermsDef source_terms_def_;
			map<string,BoundaryConditionsDef> bc_map_elec_hydro=ReadBoundaryConditionsHydroPhys(file_name_bc,source_terms_def_);
			bc_map=bc_map_elec_hydro["elec"];
			bc_map_hydro=bc_map_elec_hydro["hydro"];
			source_terms=source_terms_def_;
		}
		else if (simu_option!=DFN_GENERATION&&simu_option!=DFN_CTRW){
			cout << "WARNING in SimuParameters (Parameters.cpp): simu_option not defined" << endl;
		}
		/*SourceTermsDef source_terms_def_;
		map<string,BoundaryConditionsDef> bc_map_elec_hydro=ReadBoundaryConditionsHydroPhys(file_name_bc,source_terms_def_);
		bc_map=bc_map_elec_hydro["elec"];
		bc_map_hydro=bc_map_elec_hydro["hydro"];
		source_terms=source_terms_def_;*/
	}
}

/**********************************/
/* Functions for DomainParameters */
/**********************************/
DomainParameters::DomainParameters(){Lx=0;Ly=0;mat_cond=0;mat_perm=0;}
DomainParameters::DomainParameters(string file_name){
	Lx=0;Ly=0;mat_cond=0;mat_perm=0;
	ifstream fichier(file_name.c_str());
	if (fichier.is_open()){
		fichier >> Lx;
		fichier >> Ly;
		fichier >> mat_cond;
		fichier >> mat_perm;
	}
}

/*********************************/
/* Functions for FilesParameters */
/*********************************/
FilesParameters::FilesParameters(){
	/*cout << "Enter the path for Input and Output folders" << endl;
	cin >> code_path;*/
	// 1. Read the type of simulations and define input path
	//code_path="/Users/roubinet/Documents/Projects/UNIL/ElectricalResistivity/Code/Code2D";
	code_path="./..";
	string simu_file_name=code_path+"/Input/SimuType.txt";
	ifstream fichier1(simu_file_name.c_str());
	string simu_name;
	if (fichier1.is_open()){fichier1 >> simu_name;}
	else{cout << "WARNING: Parameters files not found" << endl;}
	input_path=code_path+"/Input/"+simu_name+"/";
	output_path=code_path+"/Output/"+simu_name+"/";

	string file_name=input_path+"FileNames.txt";
	ifstream fichier2(file_name.c_str());
	if (fichier2.is_open()){
		fichier2 >> file_name_simu;
		fichier2 >> file_name_domain;
		fichier2 >> file_name_DFN;
		fichier2 >> file_name_bc;
		fichier2 >> file_name_electrode_position;
		fichier2 >> output_file1;
		fichier2 >> output_file2;
		fichier2 >> output_file3;
		fichier2 >> output_file4;
		fichier2 >> output_file5;
		fichier2 >> output_file6;
		fichier2 >> output_file7;
	}
	else{cout << "Parameters files not found" << endl;}
}

/****************************/
/* Functions for Parameters */
/****************************/
Parameters::Parameters(){
	// 1. Domain description
	string file_name=files_param.input_path+files_param.file_name_domain;
	domain_param=DomainParameters(file_name);
	// 2. Simulation parameters
	file_name=files_param.input_path+files_param.file_name_simu;
	string file_name_bc=files_param.input_path+files_param.file_name_bc;
	simu_param=SimuParameters(file_name,file_name_bc);
}

map<double,double> ReadFileQeff(string input_path){
	map<double,double> Qeff_Fractures;
	string file_name=input_path+"Qeff_Fractures.txt";
	ifstream fichier(file_name.c_str());
	int nb_values;double aperture,Qeff;
	if (fichier.is_open()){
		fichier >> nb_values;
		for (int i=1;i<=nb_values;i++){
			fichier >> aperture;
			fichier >> Qeff;
			Qeff_Fractures[aperture]=Qeff;
		}
	}
	else{cout << "Parameters files not found" << endl;}
	return Qeff_Fractures;
}
