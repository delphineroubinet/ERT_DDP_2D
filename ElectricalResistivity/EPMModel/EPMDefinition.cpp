/*
 * EPMDefinition.cpp
 *
 *  Created on: Apr 25, 2013
 *      Author: delphineroubinet
 */

#include "EPMDefinition.h"
#include "../DDPModel/DDPDFNFunctions.h"
#include "../Utilitaries/Storage/Structures.h"


using namespace std;


// return the coefficients required for the linear system where coeff1 is the coeff for the cell (i,j), coeff2 for its neighbor and coeff3 for the second member
void EPMSystem::DefinitionLinearSystem(int i,int j,string border){
	// 0. Variables
	int index_center=return_index(i,j,Ny),index_neigh=-1;
	double coeff1,coeff2,coeff3;
	CoefficientsLinearSystem(i,j,Nx,Ny,border,bc_def_epm,porous_cond,delta_x,delta_y,coeff1,coeff2,coeff3,index_neigh);
	// 2. Matrix and vector affectation
	matrix_syst(index_center,index_center)+=coeff1;
	if (index_neigh!=-1){matrix_syst(index_center,index_neigh)+=coeff2;}
	vector_syst(index_center)+=coeff3;
}

// Solve the electric potential
ublas_matrix EPMSystem::PotentialComputation(){
	// Linear system solution
	ublas_vector solution=LinearSystemSolving(matrix_syst,vector_syst);
	// 3. Conversion from vector to matrix
	ublas_matrix potential(Nx,Ny);
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			potential(i,j)=solution(return_index(i,j,Ny));
		}
	}
	this->potential=potential;
	return potential;
}

void EPMSystem::print_bc_def(){
	for (BoundaryConditionsEPM::iterator it1=bc_def_epm.begin();it1!=bc_def_epm.end();it1++){
		print(it1->first);
		for (map<std::string,BoundaryConditions>::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
			cout << it2->first;
			it2->second.print();
		}
	}
}

void EPMSystem::SourceTermsImplementation(){
	for (SourceTermsEPM::iterator it=source_terms_epm.begin();it!=source_terms_epm.end();it++){
		int index_cell=return_index(it->first.first,it->first.second,Ny);
		vector_syst(index_cell)+=it->second;
	}
}

EPMSystem::EPMSystem(Parameters param,NetworkMeshes net_mesh){
	// 0. Parameters and variables
	// Simulation parameters
	Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	delta_x=param.domain_param.Lx/Nx,delta_y=param.domain_param.Ly/Ny;
	porous_cond=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	EPMConductivityDefinition(param.domain_param.mat_cond,pointcpp<double>(0,0),net_mesh);
}

// Standard linear system for porous media
EPMSystem::EPMSystem(Parameters param,Domain domain,pair<int,int>& final_elec_cells,bool modif_bc,bool option_hydro,bool option_matrix_cond_file){
	// 0. Parameters and variables
	// Simulation parameters
	Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	delta_x=param.domain_param.Lx/Nx,delta_y=param.domain_param.Ly/Ny;
	BoundaryConditionsDef bc_map;
	if (option_hydro){
		porous_cond=InitializationMatrix(Nx,Ny,ReturnConductivity(param.domain_param.mat_perm));
		bc_map=param.simu_param.bc_map_hydro;
	}
	else if (option_matrix_cond_file){
		porous_cond=TopographyData(param);
		bc_map=param.simu_param.bc_map;
	}
	else{
		porous_cond=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
		bc_map=param.simu_param.bc_map;
	}
	SourceTermsEPM source_terms_epm_;
	if (option_matrix_cond_file){bc_def_epm=BoundaryConditionsDefinitionTestCond(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_,porous_cond);}
	else{bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_);}
	source_terms_epm=source_terms_epm_;

	final_elec_cells=source_terms_epm.begin()->first;

	// Variables
	matrix_syst=InitializationMatrix(Nx*Ny,Nx*Ny);vector_syst=InitializationVector(Nx*Ny);
	// 1. Linear system definition
	//cout << "begin loop" << endl;
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			// Coefficients affectation for each border
			DefinitionLinearSystem(i,j,LEFT_BORDER);
			DefinitionLinearSystem(i,j,RIGHT_BORDER);
			DefinitionLinearSystem(i,j,BOTTOM_BORDER);
			DefinitionLinearSystem(i,j,TOP_BORDER);
		}
	}
	//cout << "end loop" << endl;
	// 2. Definition of the source terms
	SourceTermsImplementation();
	// 3. Additional boundary condition
	if (modif_bc){
		cout << "MODIFICATION BOUNDARY CONDITIONS FOR SP SIMULATIONS - electric potential at the left bottom corner is set to 0V" << endl;
		int index_center=return_index(0,0,Ny);
		for (int i=0;i<matrix_syst.size2();i++){matrix_syst(index_center,i)=0;}
		matrix_syst(index_center,index_center)=1;
		vector_syst(index_center)=0;
	}
}

ublas_matrix TopographyData(Parameters param){
	// 0. Variables
	// Check matrix size
	if (param.simu_param.EPM_param.Nx!=229||param.simu_param.EPM_param.Ny!=65){
		cout << "WARNING in TopographyData:  domain discretization not adapted to the provided data" << endl;
	}
	ublas_matrix porous_cond=InitializationMatrix(param.simu_param.EPM_param.Nx,param.simu_param.EPM_param.Ny,EPSILON_COND);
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
			porous_cond(block_indices.first,block_indices.second)=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond(block_indices.first,block_indices.second)=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond(block_indices.first,block_indices.second)=param.domain_param.mat_cond;
			block_indices=return_indices(x,z,delta_x,delta_y,-4,634);
			porous_cond(block_indices.first,block_indices.second)=param.domain_param.mat_cond;
		}
	}
	return porous_cond;
}


// Standard linear system for porous media
EPMSystem::EPMSystem(Parameters param,Domain domain,map<string,map<int,double> > flow_velocity_borders){
	// 0. Parameters and variables
	// Simulation parameters
	Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	delta_x=param.domain_param.Lx/Nx,delta_y=param.domain_param.Ly/Ny;
	BoundaryConditionsDef bc_map;

	porous_cond=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	bc_map=param.simu_param.bc_map;

	SourceTermsEPM source_terms_epm_;
	bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_);
	BoundaryConditionsEPM new_bc_def_epm;
	double perm=param.domain_param.mat_perm;
	map<int,double> flow_velocity_left=flow_velocity_borders[LEFT_BORDER],flow_velocity_right=flow_velocity_borders[RIGHT_BORDER],
			flow_velocity_bottom=flow_velocity_borders[BOTTOM_BORDER],flow_velocity_top=flow_velocity_borders[TOP_BORDER];
	for (BoundaryConditionsEPM::iterator it1=bc_def_epm.begin();it1!=bc_def_epm.end();it1++){
		map<string,BoundaryConditions> new_map;
		for (map<string,BoundaryConditions>::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
			if (it2->first==LEFT_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,-flow_velocity_left[it1->first.second]*ReturnQeff(perm)*delta_x);}
			if (it2->first==RIGHT_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,flow_velocity_right[it1->first.second]*ReturnQeff(perm)*delta_x);}
			if (it2->first==BOTTOM_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,flow_velocity_bottom[it1->first.first]*ReturnQeff(perm)*delta_y);}
			if (it2->first==TOP_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,-flow_velocity_top[it1->first.first]*ReturnQeff(perm)*delta_y);}
		}
		new_bc_def_epm[it1->first]=new_map;
	}
	bc_def_epm=new_bc_def_epm;

	cout << "MODIF BC" << endl;
	pair<double,double> top_corner=make_pair<double,double>(Nx-1,Ny-1);
	map<std::string,BoundaryConditions> bc_map_top_corner=bc_def_epm[top_corner];
	bc_map_top_corner[TOP_BORDER]=BoundaryConditions(DIRICHLET,0);
	bc_def_epm[top_corner]=bc_map_top_corner;

	source_terms_epm=source_terms_epm_;
	// Variables
	matrix_syst=InitializationMatrix(Nx*Ny,Nx*Ny);vector_syst=InitializationVector(Nx*Ny);
	// 1. Linear system definition
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			// Coefficients affectation for each border
			DefinitionLinearSystem(i,j,LEFT_BORDER);
			DefinitionLinearSystem(i,j,RIGHT_BORDER);
			DefinitionLinearSystem(i,j,BOTTOM_BORDER);
			DefinitionLinearSystem(i,j,TOP_BORDER);
		}
	}
	// 2. Definition of the source terms
	SourceTermsImplementation();
}

EPMSystem::EPMSystem(Parameters param,Domain domain,NetworkMeshes net_mesh,string option){
	// 0. Parameters and variables
	// Simulation parameters
	Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	delta_x=param.domain_param.Lx/Nx,delta_y=param.domain_param.Ly/Ny;
	EPMConductivityDefinition(param.domain_param.mat_cond,domain.min_pt,net_mesh,option);
	SourceTermsEPM source_terms_epm_;
	bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,param.simu_param.bc_map,param.simu_param.source_terms,source_terms_epm_);
	source_terms_epm=source_terms_epm_;
	// Variables
	cout << "Begin InitializationMatrix" << endl;
	matrix_syst=InitializationMatrix(Nx*Ny,Nx*Ny);
	vector_syst=InitializationVector(Nx*Ny);
	// 1. Linear system definition
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			// Coefficients affectation for each border
			DefinitionLinearSystem(i,j,LEFT_BORDER);
			DefinitionLinearSystem(i,j,RIGHT_BORDER);
			DefinitionLinearSystem(i,j,BOTTOM_BORDER);
			DefinitionLinearSystem(i,j,TOP_BORDER);
		}
	}
	cout << "End linear system" << endl;
	// 2. Definition of the source terms
	SourceTermsImplementation();
}

// return the matrix of conductivity taking into the porous domain conductivity (matrix) and the fractures (by projection)
void EPMSystem::EPMConductivityDefinition(double porous_cond_scalar,pointcpp<double> min_domain,NetworkMeshes net_mesh,string option){

	// 1. Conductivity of the matrix part
	porous_cond=InitializationMatrix(Nx,Ny,porous_cond_scalar);

	// 2. Conductivity of the fracture part by projection of the fractures
	if (net_mesh.meshes.size()!=0 ){
		// 2.1. Decomposition of the fractures into small fractures included in meshes
		if (option==INTERSECTION){
			FracturesIntersectionGrid(Nx,Ny,net_mesh);
		}

		// 2.2. Determine the meshes containing a bit of fracture
		CgalPoint2D center;pair<int,int> indices;
		for (vector<FractureMesh>::iterator it=net_mesh.meshes.begin();it!=net_mesh.meshes.end();it++){
			center=it->ReturnCenter();
			indices=return_indices((double)center.x(),(double)center.y(),delta_x,delta_y,min_domain.i,min_domain.j);
			porous_cond(indices.first,indices.second)=porous_cond(indices.first,indices.second)+it->aperture*(it->conductivity-porous_cond(indices.first,indices.second))/delta_x;
			if (!exist_in_vector(fract_indices,indices)){
				fract_indices.push_back(indices);
			}
		}
	}
}

map<int,EPMSystem> EPMSystem::DefineSubEPMFract(map<int,Domain> new_domains,SubNetworkMap network_map,double cond_mat,string option){
	map<int,EPMSystem> new_epm_models;

	// Definition of the subdomains
	for (map<int,Domain>::iterator it=new_domains.begin();it!=new_domains.end();it++){
		EPMSystem new_epm;
		// Discretization parameters
		new_epm.delta_x=this->delta_x;
		new_epm.delta_y=this->delta_y;
		new_epm.Nx=it->second.domain_size_x()/new_epm.delta_x;
		new_epm.Ny=it->second.domain_size_y()/new_epm.delta_y;
		// Conductivity and fracture position
		new_epm.EPMConductivityDefinition(cond_mat,it->second.min_pt,network_map[it->first],option);
		// Affectation in the map
		new_epm_models[it->first]=new_epm;
	}

	// Extraction of the conductivity and potential
	//map<int,ublas_matrix> new_cond_map=ExtractMatrixMap(this->porous_cond,new_domains,new_epm_models);
	map<int,ublas_matrix> new_potential=ExtractMatrixMap(this->potential,new_domains,new_epm_models);

	// Affectation
	for (map<int,EPMSystem>::iterator it=new_epm_models.begin();it!=new_epm_models.end();it++){
		it->second.potential=new_potential[it->first];
	}
	return new_epm_models;
}

map<int,EPMSystem> EPMSystem::DefineSubEPM(map<int,Domain> new_domains,double cond_mat){
	map<int,EPMSystem> new_epm_models;

	// Definition of the subdomains
	for (map<int,Domain>::iterator it=new_domains.begin();it!=new_domains.end();it++){
		EPMSystem new_epm;
		// Discretization parameters
		new_epm.delta_x=this->delta_x;
		new_epm.delta_y=this->delta_y;
		new_epm.Nx=(floor)(it->second.domain_size_x()/new_epm.delta_x);
		new_epm.Ny=(floor)(it->second.domain_size_y()/new_epm.delta_y);
		// Conductivity and fracture position
		new_epm.EPMConductivityDefinition(cond_mat,it->second.min_pt);
		// Affectation in the map
		new_epm_models[it->first]=new_epm;
	}

	// Extraction of the conductivity and potential
	map<int,ublas_matrix> new_cond_map=ExtractMatrixMap(this->porous_cond,new_domains,new_epm_models);
	map<int,ublas_matrix> new_potential=ExtractMatrixMap(this->potential,new_domains,new_epm_models);

	// Affectation
	for (map<int,EPMSystem>::iterator it=new_epm_models.begin();it!=new_epm_models.end();it++){
		it->second.potential=new_potential[it->first];
	}
	return new_epm_models;
}

map<int,ublas_matrix> ExtractMatrixMap(ublas_matrix init_matrix,map<int,Domain> domain_map,map<int,EPMSystem> epm_model){

	map<int,ublas_matrix> extracted_mat;

	pair<int,int> ext1,ext2;
	for (map<int,Domain>::iterator it=domain_map.begin();it!=domain_map.end();it++){
		ext1=return_indices(it->second.min_pt.i+0.5*epm_model[it->first].delta_x,it->second.min_pt.j+0.5*epm_model[it->first].delta_y,
				epm_model[it->first].delta_x,epm_model[it->first].delta_y,it->second.min_pt.i,it->second.min_pt.j);
		ext2=return_indices(it->second.max_pt.i-0.5*epm_model[it->first].delta_x,it->second.max_pt.j-0.5*epm_model[it->first].delta_y,
				epm_model[it->first].delta_x,epm_model[it->first].delta_y,it->second.min_pt.i,it->second.min_pt.j);
		/*ext1=return_indices(it->second.min_pt.i+0.5*epm_model[it->first].delta_x,it->second.min_pt.j+0.5*epm_model[it->first].delta_y,
				epm_model[it->first].delta_x,epm_model[it->first].delta_y);
		ext2=return_indices(it->second.max_pt.i-0.5*epm_model[it->first].delta_x,it->second.max_pt.j-0.5*epm_model[it->first].delta_y,
				epm_model[it->first].delta_x,epm_model[it->first].delta_y);*/
		extracted_mat[it->first]=ExtractMatrix(init_matrix,ext1.first,ext2.first,ext1.second,ext2.second);
	}

	return extracted_mat;
}

map<int,double> AveragedMatrices(map<int,EPMSystem> epm_models){
	map<int,double> averaged_potential;
	for (map<int,EPMSystem>::iterator it=epm_models.begin();it!=epm_models.end();it++){
		averaged_potential[it->first]=AveragedMatrix(it->second.potential);
	}

	return averaged_potential;
}

EPMVisu PotentialComputationEPM(Parameters param,Domain domain,pair<int,int>& final_elec_cells,double min_visu,double max_visu,bool modif_bc,bool option_hydro,bool option_matrix_cond_file){
	EPMSystem epd_model(param,domain,final_elec_cells,modif_bc,option_hydro,option_matrix_cond_file);
	ublas_matrix potential=epd_model.PotentialComputation();
	return EPMVisu(domain.domain_size_x(),domain.domain_size_y(),potential,min_visu,max_visu);
}

EPMVisu PotentialComputationEPMDFN(Parameters param,Domain domain,NetworkMeshes net_mesh,double min_visu,double max_visu){
	EPMSystem epd_model(param,domain,net_mesh);
	ublas_matrix potential=epd_model.PotentialComputation();
	cout << min_matrix(potential) << " " << max_matrix(potential) << endl;
	return EPMVisu(domain.domain_size_x(),domain.domain_size_y(),potential,min_visu,max_visu);
}

// source term computation for self-potential from the flow velocities
SourceTermsEPM ComputeSourceTermFromFlowEPM1(Parameters param,ublas_matrix flow_velocity_x,ublas_matrix flow_velocity_y,map<int,double> flow_velocity_left,map<int,double> flow_velocity_bottom){
	SourceTermsEPM source_term_EPM;
	int Nx=flow_velocity_x.size1(),Ny=flow_velocity_x.size2();
	double delta_x=param.domain_param.Lx/(double)Nx,delta_y=param.domain_param.Ly/(double)Ny;
	double Qeff=ReturnQeff(param.domain_param.mat_perm);
	cout << "Implemented for a constant matrix permeability" << endl;

	// Loop on the blocks
	for (int i=1;i<Nx;i++){
		for (int j=1;j<Ny;j++){
			source_term_EPM[make_pair(i,j)]=-Qeff*(-flow_velocity_x(i-1,j)*delta_y+flow_velocity_x(i,j)*delta_y-flow_velocity_y(i,j-1)*delta_x+flow_velocity_y(i,j)*delta_x);
		}
	}
	// column i=0
	for (int j=1;j<Ny;j++){
		source_term_EPM[make_pair(0,j)]=-Qeff*(-flow_velocity_left[j]*delta_y+flow_velocity_x(0,j)*delta_y-flow_velocity_y(0,j-1)*delta_x+flow_velocity_y(0,j)*delta_x);
	}
	// row j=0
	for (int i=1;i<Nx;i++){
		source_term_EPM[make_pair(i,0)]=-Qeff*(-flow_velocity_x(i-1,0)*delta_y+flow_velocity_x(i,0)*delta_y-flow_velocity_bottom[i]*delta_x+flow_velocity_y(i,0)*delta_x);
	}
	// corner i=0,j=0
	source_term_EPM[make_pair(0,0)]=-Qeff*(-flow_velocity_left[0]*delta_y+flow_velocity_x(0,0)*delta_y-flow_velocity_bottom[0]*delta_x+flow_velocity_y(0,0)*delta_x);
	return source_term_EPM;
}

SourceTermsEPM ComputeSourceTermFromFlowEPM2(Parameters param,SubNetworkMap subnetwork_map,ublas_matrix flow_velocity_x,ublas_matrix flow_velocity_y,map<int,double> flow_velocity_left,map<int,double> flow_velocity_bottom){
	SourceTermsEPM source_term_EPM;
	int Nx=flow_velocity_x.size1(),Ny=flow_velocity_x.size2();
	double delta_x=param.domain_param.Lx/(double)Nx,delta_y=param.domain_param.Ly/(double)Ny;
	double Qeff=ReturnQeff(param.domain_param.mat_perm);
	cout << "Implemented for a constant matrix permeability" << endl;

	int ind_i,ind_j;pair<int,int> indices;
	for (SubNetworkMap::iterator it=subnetwork_map.begin();it!=subnetwork_map.end();it++){
		if (it->second.meshes.size()>0){
			indices=return_indices(it->first,Ny);
			ind_i=indices.first,ind_j=indices.second;

			if (ind_i==0&&ind_j==0){
				source_term_EPM[make_pair(0,0)]=-Qeff*(-flow_velocity_left[0]*delta_x+flow_velocity_x(0,0)*delta_x-flow_velocity_bottom[0]*delta_y+flow_velocity_y(0,0)*delta_y);
			}
			else if (ind_i==0){
				source_term_EPM[make_pair(0,ind_j)]=-Qeff*(-flow_velocity_left[ind_j]*delta_x+flow_velocity_x(0,ind_j)*delta_x-flow_velocity_y(0,ind_j-1)*delta_y+flow_velocity_y(0,ind_j)*delta_y);
			}
			else if (ind_j==0){
				source_term_EPM[make_pair(ind_i,0)]=-Qeff*(-flow_velocity_x(ind_i-1,0)*delta_x+flow_velocity_x(ind_i,0)*delta_x-flow_velocity_bottom[ind_i]*delta_y+flow_velocity_y(ind_i,0)*delta_y);
			}
			else{
				source_term_EPM[make_pair(ind_i,ind_j)]=-Qeff*(-flow_velocity_x(ind_i-1,ind_j)*delta_x+flow_velocity_x(ind_i,ind_j)*delta_x-flow_velocity_y(ind_i,ind_j-1)*delta_y+flow_velocity_y(ind_i,ind_j)*delta_y);
			}
		}
	}

	return source_term_EPM;
}


double ReturnQeff(double mat_perm){
	double value=-9.2349-0.8219*std::log10(mat_perm);
	return std::pow(10.,value);
}

double ReturnConductivity(double perm){
	return perm*RHO*G/MU;
}

