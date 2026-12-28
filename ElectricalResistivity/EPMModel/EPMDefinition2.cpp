/*
 * EPMDefinition.cpp
 *
 *  Created on: Apr 25, 2013
 *      Author: delphineroubinet
 */

#include "EPMDefinition2.h"
#include "../Utilitaries/Storage/Structures.h"


using namespace std;


// return the coefficients required for the linear system where coeff1 is the coeff for the cell (i,j), coeff2 for its neighbor and coeff3 for the second member
void EPMSystem2::DefinitionLinearSystem(int i,int j,string border){
	// 0. Variables
	int index_center=return_index(i,j,Ny),index_neigh=-1;
	double coeff1,coeff2,coeff3;
	CoefficientsLinearSystem2(i,j,Nx,Ny,border,bc_def_epm,porous_cond,delta_x,delta_y,coeff1,coeff2,coeff3,index_neigh);
	// 2. Matrix and vector affectation
	matrix_syst[index_center][index_center]+=coeff1;
	if (index_neigh!=-1){matrix_syst[index_center][index_neigh]+=coeff2;}
	vector_syst[index_center]+=coeff3;
}

// Solve the electric potential
ublas_matrix EPMSystem2::PotentialComputation(){
	cout << "WARNING in PotentialComputation: function commented" << endl;
	// Linear system solution
/*	ublas_vector solution=LinearSystemSolving(matrix_syst,vector_syst);
	// 3. Conversion from vector to matrix
	ublas_matrix potential(Nx,Ny);
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			potential(i,j)=solution(return_index(i,j,Ny));
		}
	}
	this->potential=potential;
	return potential;*/
	return ublas_matrix();
}

void EPMSystem2::SourceTermsImplementation(){
	cout << "WARNING in SourceTermsImplementation: function commented" << endl;
	/*for (SourceTermsEPM::iterator it=source_terms_epm.begin();it!=source_terms_epm.end();it++){
		int index_cell=return_index(it->first.first,it->first.second,Ny);
		vector_syst(index_cell)+=it->second;
	}*/
}

// Standard linear system for porous media
EPMSystem2::EPMSystem2(Parameters param,Domain domain,bool modif_bc,bool option_hydro,bool option_matrix_cond_file){
	// 0. Parameters and variables
	// Simulation parameters
	Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	delta_x=param.domain_param.Lx/Nx,delta_y=param.domain_param.Ly/Ny;
	BoundaryConditionsDef bc_map;

	// Matrices and vector definition
	porous_cond=(double**)calloc(Nx,sizeof(double*));
	matrix_syst=(double**)calloc(Nx*Ny,sizeof(double*));
	vector_syst=(double*)calloc(Nx*Ny,sizeof(double));
	for (int i=0;i<Nx;i++){
		porous_cond[i]=(double*)calloc(Ny,sizeof(double));
	}
	for (int i=0;i<Nx*Ny;i++){
		matrix_syst[i]=(double*)calloc(Nx*Ny,sizeof(double));
	}

	// Definition of the conductivity
	if (option_hydro){
		cout << "OPTION NOT IMPLEMENTED" << endl;
	}
	else if (option_matrix_cond_file){
		TopographyData2(param,porous_cond);
		bc_map=param.simu_param.bc_map;
	}
	else{
		InitializationMatrix(Nx,Ny,param.domain_param.mat_cond,porous_cond);
		bc_map=param.simu_param.bc_map;
	}
	SourceTermsEPM source_terms_epm_;
	if (option_matrix_cond_file){bc_def_epm=BoundaryConditionsDefinitionTestCond2(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_,porous_cond);}
	else{bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_);}
	source_terms_epm=source_terms_epm_;

	// Variables
	cout << "begin initialization" << endl;
	InitializationMatrix(Nx*Ny,Nx*Ny,0.0,matrix_syst);InitializationVector(Nx*Ny,0.0,vector_syst);
	cout << "end initialization" << endl;
	// 1. Linear system definition
	cout << "begin loop" << endl;
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			// Coefficients affectation for each border
			DefinitionLinearSystem(i,j,LEFT_BORDER);
			DefinitionLinearSystem(i,j,RIGHT_BORDER);
			DefinitionLinearSystem(i,j,BOTTOM_BORDER);
			DefinitionLinearSystem(i,j,TOP_BORDER);
		}
	}
	cout << "end loop" << endl;
	// 2. Definition of the source terms
/*	cout << "begin SourceTermsImplementation" << endl;
	SourceTermsImplementation();
	cout << "end SourceTermsImplementation" << endl;
	// 3. Additional boundary condition
	if (modif_bc){
		cout << "MODIF BC - NODE IN THE MIDDLE OF THE DOMAIN" << endl;
		int index_center=return_index(domain.domain_size_x()*0.5,domain.domain_size_y()*0.5,Ny);
		for (int i=0;i<Nx;i++){
			matrix_syst(i,index_center)=0;
		}
		matrix_syst(index_center,index_center)=1;
		vector_syst(index_center)=0;
	}*/
}

void TopographyData2(Parameters param,double** porous_cond){
	// 0. Variables
	// Check matrix size
	if (param.simu_param.EPM_param.Nx!=229||param.simu_param.EPM_param.Ny!=65){
		cout << "WARNING in TopographyData:  domain discretization not adapted to the provided data" << endl;
	}
	InitializationMatrix(param.simu_param.EPM_param.Nx,param.simu_param.EPM_param.Ny,1e-20,porous_cond);
	// 1. Read the file describing the cells for which the electrical conductivity is not equal to 0
	string file_name=param.files_param.input_path+param.files_param.output_file1;
	ifstream fichier(file_name.c_str());
	if (fichier.is_open()){
		double x,z,delta_x=param.domain_param.Lx/param.simu_param.EPM_param.Nx,delta_y=param.domain_param.Ly/param.simu_param.EPM_param.Ny;
		pair<int,int> block_indices;
		while (!fichier.eof()){
			fichier >> x >> z;
			// Adaptation between finite element (Nolween) and finite volume (this code) methods
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond[block_indices.first][block_indices.second]=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond[block_indices.first][block_indices.second]=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond[block_indices.first][block_indices.second]=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond[block_indices.first][block_indices.second]=param.domain_param.mat_cond;
		}
	}
}

EPMVisu PotentialComputationEPM2(Parameters param,Domain domain,double min_visu,double max_visu,bool modif_bc,bool option_hydro,bool option_matrix_cond_file){
	EPMSystem2 epd_model(param,domain,modif_bc,option_hydro,option_matrix_cond_file);
	ublas_matrix potential;//=epd_model.PotentialComputation();
	cout << "WARNING in PotentialComputationEPM2: PotentialComputation commented" << endl;
	return EPMVisu(domain.domain_size_x(),domain.domain_size_y(),potential,min_visu,max_visu);
}
