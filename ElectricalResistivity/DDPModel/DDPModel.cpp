/*
 * DDPModel.cpp
 *
 *  Created on: Apr 29, 2013
 *      Author: delphineroubinet
 */

#include "DDPModel.h"
#include "../DFNModel/DFNComputation.h"
#include "../EPMModel/EPMDefinition.h"
#include "../Utilitaries/Storage/UblasStructures.h"
#include "DDPDFNFunctions.h"
#include "ExchangeFunctions.h"

using namespace std;


void DDPModel::DefinitionLinearSystem(int index_center,pair<int,int> block_indices,string border){
	// 0. Variables
	double coeff1,coeff2,coeff3;
	int index_neigh=-1;
	CoefficientsLinearSystem(block_indices.first,block_indices.second,Nx,Ny,border,bc_def_epm,porous_cond,delta_x,delta_y,coeff1,coeff2,coeff3,index_neigh);
	// 2. Matrix and vector affectation
	matrix_syst(index_center,index_center)+=coeff1;
	if (index_neigh!=-1){matrix_syst(index_center,index_neigh+nb_nodes_fract)+=coeff2;}
	vector_syst(index_center)+=coeff3;
}

// Affectation of the coefficients in the DDP linear system corresponding to the porous domain definition with exchange with the DFN
void DDPModel::PorousDDPLinearSystem(vector<FractureMesh> subnet_meshes,int index_block,double alpha_block,double alpha_block_hydro,bool option_SP,bool option_hydro){
	// 0. Variables
	// Block indexes
	int index_center=index_block+nb_nodes_fract;
	pair<int,int> block_indices=return_indices(index_block,Ny);
	double coeff1=0,coeff2=0,coeff3=0,coeff1_hydro=0,coeff2_hydro=0,coeff3_hydro=0,gammaSP=0,ave_head_fract;
	double k_fract_hydro;

	// 1. Regular finite volume method for a porous domain
	// Linear system definition for each border of the studied block
	DefinitionLinearSystem(index_center,block_indices,LEFT_BORDER);
	DefinitionLinearSystem(index_center,block_indices,RIGHT_BORDER);
	DefinitionLinearSystem(index_center,block_indices,BOTTOM_BORDER);
	DefinitionLinearSystem(index_center,block_indices,TOP_BORDER);

	// 2. Additional part for fracture-matrix interaction
	for (vector<FractureMesh>::iterator it1=subnet_meshes.begin();it1!=subnet_meshes.end();it1++){
		k_fract_hydro=alpha_block_hydro/(it1->ReturnConductance());
		if (option_hydro){
			CumulatePotFractCoeff(it1->ReturnLength(),k_fract_hydro,coeff1,coeff2,coeff3);
		}
		else{
			CumulatePotFractCoeff(it1->ReturnLength(),alpha_block/(it1->conductivity*it1->aperture),coeff1,coeff2,coeff3);
			if (option_SP){
				CumulatePotFractCoeff(it1->ReturnLength(),k_fract_hydro,coeff1_hydro,coeff2_hydro,coeff3_hydro);
				ave_head_fract=(coeff1_hydro*vector_hydro_head[it1->p_ori.index]+coeff2_hydro*vector_hydro_head[it1->p_tar.index]+coeff3_hydro*matrix_hydro_head(block_indices.first,block_indices.second))/it1->ReturnLength();
				//double Qeff=ReturnQeff(porous_perm(block_indices.first,block_indices.second));
				double Qeff=it1->ReturnQeff();
				gammaSP=-Qeff*alpha_block_hydro*(matrix_hydro_head(block_indices.first,block_indices.second)-ave_head_fract);
			}
		}
		matrix_syst(index_center,it1->p_ori.index)-=alpha_block*coeff1;
		matrix_syst(index_center,it1->p_tar.index)-=alpha_block*coeff2;
		matrix_syst(index_center,index_center)+=-alpha_block*coeff3+alpha_block*it1->ReturnLength();
		vector_syst(index_center)+=gammaSP*it1->ReturnLength();
	}
}

// Affectation of coefficients corresponding to the boundary conditions of the DFN system
void DDPModel::BCDDPLinearSystem(){

	NodeFracturesMap node_fract_map=ReturnNodeFracturesMap(subnetwork_map);
	ElecPropMap elec_prop_map;int index_block;

	for (BoundaryConditionsDFN::iterator it1=bc_map.begin();it1!=bc_map.end();it1++){
		// electric potential affectation
		if (it1->second.bc_type==DIRICHLET){
			// cancel previous values
			//for (int i=0;i<matrix_syst.size2();i++){matrix_syst(it1->first,i)=0;}

			// loop only on the values related to this node
			// fracture nodes
			elec_prop_map=node_fract_map[it1->first];
			for (ElecPropMap::iterator it2=elec_prop_map.begin(); it2!=elec_prop_map.end(); it2++){
				matrix_syst(it1->first,it2->first)=0;
			}
			// matrix nodes
			index_block=ReturnBlockIndex(subnetwork_map,it1->first);
			matrix_syst(it1->first,index_block+nb_nodes_fract)=0;

			// new value affectation
			matrix_syst(it1->first,it1->first)=1;
			vector_syst(it1->first)=it1->second.bc_value;
		}
		// electric current affectation
		else if (it1->second.bc_type==NEUMANN){
			vector_syst(it1->first)=it1->second.bc_value;
		}
		else if (it1->second.bc_type==MIXED_BC){cout << "WARNING in DFNComputation.cpp: boundary condition not implemented" << endl;}
		else{cout << "WARNING in DFNComputation.cpp: boundary condition not implemented" << endl;}
	}
}

// Affect the corresponding coefficient in the linear system for a given subnetwork (network at the block-scale)
void DDPModel::DFNDDPLinearSystem(vector<FractureMesh> subnet_meshes,int index_block,double alpha_block,double alpha_block_hydro,bool option_SP,bool option_hydro){
	// 0. Variables
	double coeff,coeff_hydro,L,a1_index1,a2_index1,a3_index1,a1_index2,a2_index2,a3_index2,k_fract,k_fract_hydro,gammaSP=0;
	double coeff1_hydro,coeff2_hydro,coeff3_hydro,ave_head_fract;
	int index1,index2;
	pair<int,int> block_indices=return_indices(index_block,Ny);
	// 1. Loop on the fractures for coefficient affectation and data updating
	for (vector<FractureMesh>::iterator it1=subnet_meshes.begin();it1!=subnet_meshes.end();it1++){

		// 1.1. Coefficients definition and affectation
		L=it1->ReturnLength();
		index1=it1->p_ori.index,index2=it1->p_tar.index;

		// hydro constante
		coeff_hydro=it1->aperture*it1->ReturnConductance();
		k_fract_hydro=alpha_block_hydro/(it1->ReturnConductance());
		if (option_hydro){
			coeff=coeff_hydro;
			k_fract=k_fract_hydro;
			// linear system coefficients for the first and second nodes
			ReturnDerivativeCoeffFull(0,L,k_fract,a1_index1,a2_index1,a3_index1);
			ReturnDerivativeCoeffFull(L,L,k_fract,a1_index2,a2_index2,a3_index2);
		}
		else{
			coeff=it1->aperture*it1->conductivity;
			k_fract=alpha_block/(it1->conductivity*it1->aperture);

			// Standard coeff
			ReturnDerivativeCoeffFull(0,L,k_fract,a1_index1,a2_index1,a3_index1);
			ReturnDerivativeCoeffFull(L,L,k_fract,a1_index2,a2_index2,a3_index2);

			if (option_SP){
				CumulatePotFractCoeff(it1->ReturnLength(),k_fract_hydro,coeff1_hydro,coeff2_hydro,coeff3_hydro);
				ave_head_fract=(coeff1_hydro*vector_hydro_head[it1->p_ori.index]+coeff2_hydro*vector_hydro_head[it1->p_tar.index]+coeff3_hydro*matrix_hydro_head(block_indices.first,block_indices.second))/it1->ReturnLength();
				//double Qeff=ReturnQeff(porous_perm(block_indices.first,block_indices.second));
				double Qeff=it1->ReturnQeff();
				gammaSP=-Qeff*alpha_block_hydro*(matrix_hydro_head(block_indices.first,block_indices.second)-ave_head_fract)/alpha_block;
			}
		}

		/*if (coeff>1e10){cout << "coeff = " << coeff << endl;}
		if (a1_index1>1e10){cout << "a1_index1 = " << a1_index1 << endl;}
		if (a2_index1>1e10){cout << "a2_index1 = " << a2_index1 << endl;}
		if (a3_index1>1e10){cout << "a3_index1 = " << a3_index1 << endl;}
		if (gammaSP>1e10){cout << "gammaSP = " << gammaSP << endl;}

		if (a1_index2>1e10){cout << "a1_index2 = " << a1_index2 << endl;}
		if (a2_index2>1e10){cout << "a2_index2 = " << a2_index2 << endl;}
		if (a3_index2>1e10){cout << "a3_index2 = " << a3_index2 << endl;}*/

		// fracture value affectation for the node1 (x=0 or phi_i)
		matrix_syst(index1,index1)+=coeff*a1_index1;
		matrix_syst(index1,index2)+=coeff*a2_index1;
		matrix_syst(index1,index_block+nb_nodes_fract)+=coeff*a3_index1;
		vector_syst(index1)+=coeff*a3_index1*gammaSP;
		// fracture value affectation for the node2 (x=L or phi_(i+1))
		matrix_syst(index2,index1)-=coeff*a1_index2;
		matrix_syst(index2,index2)-=coeff*a2_index2;
		matrix_syst(index2,index_block+nb_nodes_fract)-=coeff*a3_index2;
		vector_syst(index2)-=coeff*a3_index2*gammaSP;
	}
}

// Distribute the potential in fracture and matrix potential from the global solution
void DDPModel::PotentialFractureMatrixDistribution(ublas_vector potential,ublas_vector& DFNPotential,ublas_matrix& PorousPotential,bool option_hydro){
	// 1. DFN potential
	for (int i=0;i<DFNPotential.size();i++){
		DFNPotential(i)=potential(i);
	}
	// 2. Porous potential
	for (int i=0;i<PorousPotential.size1();i++){
		for (int j=0;j<PorousPotential.size2();j++){
			PorousPotential(i,j)=potential(return_index(i,j,Ny)+nb_nodes_fract);
		}
	}

	// 3. Integration of fracture values in the matrix potential
	bool int_fract=false;
	if (int_fract){
		// For each matrix block, we want to determine if a fracture passes through the block center
		// If yes, the matrix value is replaced by the fracture value at this position
		for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
			CgalPoint2D block_center=it1->second.domain.ReturnDomainCenter();
			for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
				if (it2->ReturnSegment().has_on(block_center)){
					// evaluate the fracture potential at this position
					pair<int,int> block_indices=return_indices(it1->first,Ny);
					double xf=distance_2D(it2->p_ori.p,block_center);
					double alpha_block=ReturnAlphaBlock(porous_cond(block_indices.first,block_indices.second),delta_x,delta_y,it1->second);
					double k=0;
					if (option_hydro){k=alpha_block/(it2->ReturnConductance()*it2->aperture);}
					else{k=alpha_block/(it2->conductivity*it2->aperture);}
					double matrix_pot=PorousPotential(block_indices.first,block_indices.second);
					PorousPotential(block_indices.first,block_indices.second)=AnalyticalSolutionFractureMatrix(xf,it2->ReturnLength(),DFNPotential(it2->p_ori.index),DFNPotential(it2->p_tar.index),k,matrix_pot);
				}
			}
		}
	}
}

// Electric potential computation for DDP model
void DDPModel::ComputePotential(ublas_vector& DFNPotential,ublas_matrix& PorousPotential,bool option_SP,bool option_hydro,bool option_BC){
	// 0. Variables and parameters definition
	// Variables
	double alpha_block,alpha_block_hydro,porous_cond_block;pair<int,int> block_indices;
	AlphaBlock=InitializationMatrix(Nx,Ny);
	AlphaBlockHydro=InitializationMatrix(Nx,Ny);
	// Potential matrices initialization
	PorousPotential=InitializationMatrix(Nx,Ny);
	DFNPotential=InitializationVector(nb_nodes_fract,nb_nodes_fract);
	// Linear system initialization
	matrix_syst=InitializationMatrix(nb_nodes_fract+Nx*Ny,nb_nodes_fract+Nx*Ny);
	vector_syst=InitializationVector(nb_nodes_fract+Nx*Ny);

	// 1. Build linear system
	// Loop on the blocks (or subnetwork)
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		// 1.1. Block properties definition
		block_indices=return_indices(it1->first,Ny);
		porous_cond_block=porous_cond(block_indices.first,block_indices.second);
		alpha_block=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,it1->second);
		alpha_block_hydro=ReturnAlphaBlock(porous_cond_hydro(block_indices.first,block_indices.second),delta_x,delta_y,it1->second);
		AlphaBlock(block_indices.first,block_indices.second)=alpha_block;
		AlphaBlockHydro(block_indices.first,block_indices.second)=alpha_block_hydro;
		// 1.2. DFN part affectation and fracture data computation
		DFNDDPLinearSystem(it1->second.meshes,it1->first,alpha_block,alpha_block_hydro,option_SP,option_hydro);
		// 1.3. Porous part affectation
		PorousDDPLinearSystem(it1->second.meshes,it1->first,alpha_block,alpha_block_hydro,option_SP,option_hydro);
	}

	// 2. Source terms
	for (SourceTermDFN::iterator it=source_terms_dfn.begin();it!=source_terms_dfn.end();it++){
		vector_syst(it->first)+=it->second;
	}

	// Source term implementation
	for (SourceTermsEPM::iterator it=source_terms_epm.begin();it!=source_terms_epm.end();it++){
		vector_syst(return_index(it->first.first,it->first.second,Ny)+nb_nodes_fract)+=it->second;
	}

	// 3. Boundary conditions for DFN-DDP
	BCDDPLinearSystem();

	if (option_BC){
		cout << "MODIFICATION BOUNDARY CONDITIONS FOR SP SIMULATIONS - electric potential at the left bottom corner is set to 0V" << endl;
		int index=return_index(0,0,Ny)+nb_nodes_fract;
		/*cout << "MODIF BC FOR ERT SIMULATIONS - NODE IN THE MIDDLE OF THE DOMAIN" << endl;
		int index=return_index(Nx*0.5,Ny*0.5,Ny)+nb_nodes_fract;*/

		for (int i=0;i<matrix_syst.size2();i++){matrix_syst(index,i)=0;}
		matrix_syst(index,index)=1;vector_syst(index)=0;
	}

	// 4. Solve linear system
	ublas_vector potential=LinearSystemSolving(matrix_syst,vector_syst);

	// 5. Distribute solution in DFN and porous potential
	PotentialFractureMatrixDistribution(potential,DFNPotential,PorousPotential,option_hydro);
}

// Electric potential computation for DDP model - remove the linea system resolution part in order to optimize the simulations for series of experiments
void DDPModel::DefineLinearSystem(ublas_vector& DFNPotential,ublas_matrix& PorousPotential,bool option_SP,bool option_hydro,bool option_BC){
	// 0. Variables and parameters definition
	// Variables
	double alpha_block,alpha_block_hydro,porous_cond_block;pair<int,int> block_indices;
	AlphaBlock=InitializationMatrix(Nx,Ny);
	AlphaBlockHydro=InitializationMatrix(Nx,Ny);
	// Potential matrices initialization
	PorousPotential=InitializationMatrix(Nx,Ny);
	DFNPotential=InitializationVector(nb_nodes_fract,nb_nodes_fract);
	// Linear system initialization
	matrix_syst=InitializationMatrix(nb_nodes_fract+Nx*Ny,nb_nodes_fract+Nx*Ny);
	vector_syst=InitializationVector(nb_nodes_fract+Nx*Ny);
	// 1. Build linear system
	// Loop on the blocks (or subnetwork)
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		// 1.1. Block properties definition
		block_indices=return_indices(it1->first,Ny);
		porous_cond_block=porous_cond(block_indices.first,block_indices.second);
		alpha_block=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,it1->second);
		alpha_block_hydro=ReturnAlphaBlock(porous_cond_hydro(block_indices.first,block_indices.second),delta_x,delta_y,it1->second);
		AlphaBlock(block_indices.first,block_indices.second)=alpha_block;
		AlphaBlockHydro(block_indices.first,block_indices.second)=alpha_block_hydro;
		// 1.2. DFN part affectation and fracture data computation
		DFNDDPLinearSystem(it1->second.meshes,it1->first,alpha_block,alpha_block_hydro,option_SP,option_hydro);
		// 1.3. Porous part affectation
		PorousDDPLinearSystem(it1->second.meshes,it1->first,alpha_block,alpha_block_hydro,option_SP,option_hydro);
	}
	// 2. Source terms
	for (SourceTermDFN::iterator it=source_terms_dfn.begin();it!=source_terms_dfn.end();it++){vector_syst(it->first)+=it->second;}
	// Source term implementation
	for (SourceTermsEPM::iterator it=source_terms_epm.begin();it!=source_terms_epm.end();it++){vector_syst(return_index(it->first.first,it->first.second,Ny)+nb_nodes_fract)+=it->second;}
	// 3. Boundary conditions for DFN-DDP
	BCDDPLinearSystem();
	if (option_BC){
		cout << "MODIFICATION BOUNDARY CONDITIONS - electric potential at the left bottom corner is set to 0V" << endl;
		int index=return_index(0,0,Ny)+nb_nodes_fract;
		/*cout << "MODIF BC FOR ERT SIMULATIONS - NODE IN THE MIDDLE OF THE DOMAIN" << endl;
		int index=return_index(Nx*0.5,Ny*0.5,Ny)+nb_nodes_fract;*/
		for (int i=0;i<matrix_syst.size2();i++){matrix_syst(index,i)=0;}
		matrix_syst(index,index)=1;vector_syst(index)=0;
	}
}

// DDP model definition
DDPModel::DDPModel(Parameters param,Domain domain,NetworkMeshes net_mesh,pair<int,int> & final_elec_cells,bool option_hydro){
	// 0. Conditions of simulation
	if (net_mesh.domain.domain_size_x()!=param.domain_param.Lx||net_mesh.domain.domain_size_y()!=param.domain_param.Ly){
		cout << "WARNING in DDPModel (DDPModel.cpp): domain lengths are not properly defined" << endl;
		return;
	}
	// 1. Porous domain definition
	// Discretization
	Nx=param.simu_param.DDP_param.Nx,Ny=param.simu_param.DDP_param.Ny;
	delta_x=param.simu_param.DDP_param.ReturnDeltax(param.domain_param.Lx);
	delta_y=param.simu_param.DDP_param.ReturnDeltay(param.domain_param.Ly);
	// Hydraulic and electrical properties
	porous_perm=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm);
	porous_cond_hydro=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm*RHO*G/MU);
	porous_cond_elec=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	if (option_hydro){porous_cond=porous_cond_hydro;}
	else{porous_cond=porous_cond_elec;}
	// Boundary conditions
	BoundaryConditionsDef bc_map_current;
	if (option_hydro){bc_map_current=param.simu_param.bc_map_hydro;}
	else{bc_map_current=param.simu_param.bc_map;}
	SourceTermsEPM source_terms_epm_;
	bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map_current,param.simu_param.source_terms,source_terms_epm_);
	source_terms_epm=source_terms_epm_;
	final_elec_cells=source_terms_epm.begin()->first;

	// 2. DFN domain definition
	// DFN boundary conditions
	if (option_hydro){
		int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0.5*domain.domain_size_x(),0.5*domain.domain_size_y()));
		/*source_terms_dfn[node_index1]=0.8*1e-3;
		cout << "MODIFICATION SOURCE TERMS FOR SP SIMULATIONS - injection at the center of the domain set to 0.8*1e-3m2/s" << endl;*/
		source_terms_dfn[node_index1]=1e-3;
		cout << "MODIFICATION SOURCE TERMS FOR SP SIMULATIONS - injection at the center of the domain set to 1e-3m2/s" << endl;
	}

	bc_map=ReturnBoundCondDFN(net_mesh.domain,bc_map_current,net_mesh.border_map,net_mesh.nodes_map);

	/*if (option_hydro){
		cout << "MODIF injection DFN" << endl;
		int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0.5*domain.domain_size_x(),0.5*domain.domain_size_y()),"warning");
		bc_map[node_index1]=BoundaryConditions(DIRICHLET,-0.3);
	}*/

	// Division of the fractured domain in subnetworks
	subnetwork_map=DDPNetworkMeshes(net_mesh,Nx,Ny);
	nb_nodes_fract=ReturnNbNodes(subnetwork_map);
}

// DDP model definition
DDPModel::DDPModel(Parameters param,Domain domain,NetworkMeshes net_mesh,bool option_hydro){
	// 0. Conditions of simulation
	if (net_mesh.domain.domain_size_x()!=param.domain_param.Lx||net_mesh.domain.domain_size_y()!=param.domain_param.Ly){
		cout << "WARNING in DDPModel (DDPModel.cpp): domain lengths are not properly defined" << endl;
		return;
	}
	// 1. Porous domain definition
	// Discretization
	Nx=param.simu_param.DDP_param.Nx,Ny=param.simu_param.DDP_param.Ny;
	delta_x=param.simu_param.DDP_param.ReturnDeltax(param.domain_param.Lx);
	delta_y=param.simu_param.DDP_param.ReturnDeltay(param.domain_param.Ly);
	// Hydraulic and electrical properties
	porous_perm=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm);
	porous_cond_hydro=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm*RHO*G/MU);
	porous_cond_elec=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	if (option_hydro){porous_cond=porous_cond_hydro;}
	else{porous_cond=porous_cond_elec;}
	// Boundary conditions
	BoundaryConditionsDef bc_map_current;
	if (option_hydro){bc_map_current=param.simu_param.bc_map_hydro;}
	else{bc_map_current=param.simu_param.bc_map;}
	SourceTermsEPM source_terms_epm_;
	bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map_current,param.simu_param.source_terms,source_terms_epm_);
	source_terms_epm=source_terms_epm_;

	// 2. DFN domain definition
	// DFN boundary conditions
	if (option_hydro){
		cout << "MODIFICATION SOURCE TERMS FOR SP SIMULATIONS - injection at the center of the domain set to 0.8*1e-3m2/s" << endl;
		int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0.5*domain.domain_size_x(),0.5*domain.domain_size_y()));
		source_terms_dfn[node_index1]=0.8*1e-3;
	}

	bc_map=ReturnBoundCondDFN(net_mesh.domain,bc_map_current,net_mesh.border_map,net_mesh.nodes_map);

	/*if (option_hydro){
		cout << "MODIF injection DFN" << endl;
		int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0.5*domain.domain_size_x(),0.5*domain.domain_size_y()),"warning");
		bc_map[node_index1]=BoundaryConditions(DIRICHLET,-0.3);
	}*/

	// Division of the fractured domain in subnetworks
	subnetwork_map=DDPNetworkMeshes(net_mesh,Nx,Ny);
	nb_nodes_fract=ReturnNbNodes(subnetwork_map);
}

// DDP model definition for electric study
DDPModel::DDPModel(Parameters param,Domain domain,NetworkMeshes net_mesh,map<string,map<int,double> > flow_velocity_borders){
	// 0. Conditions of simulation
	if (net_mesh.domain.domain_size_x()!=param.domain_param.Lx||net_mesh.domain.domain_size_y()!=param.domain_param.Ly){
		cout << "WARNING in DDPModel (DDPModel.cpp): domain lengths are not properly defined" << endl;
		return;
	}
	// 1. Porous domain definition
	Nx=param.simu_param.DDP_param.Nx,Ny=param.simu_param.DDP_param.Ny;
	delta_x=param.simu_param.DDP_param.ReturnDeltax(param.domain_param.Lx);
	delta_y=param.simu_param.DDP_param.ReturnDeltay(param.domain_param.Ly);

	BoundaryConditionsDef bc_map_current;
	// Hydraulic and electrical properties
	porous_perm=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm);
	porous_cond_hydro=InitializationMatrix(Nx,Ny,param.domain_param.mat_perm*RHO*G/MU);
	porous_cond_elec=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	porous_cond=porous_cond_elec;

	porous_cond=InitializationMatrix(Nx,Ny,param.domain_param.mat_cond);
	bc_map_current=param.simu_param.bc_map;
	SourceTermsEPM source_terms_epm_;

	bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map_current,param.simu_param.source_terms,source_terms_epm_);
	BoundaryConditionsEPM new_bc_def_epm;
	double perm=param.domain_param.mat_perm;
	map<int,double> flow_velocity_left=flow_velocity_borders[LEFT_BORDER],flow_velocity_right=flow_velocity_borders[RIGHT_BORDER],
			flow_velocity_bottom=flow_velocity_borders[BOTTOM_BORDER],flow_velocity_top=flow_velocity_borders[TOP_BORDER];
	for (BoundaryConditionsEPM::iterator it1=bc_def_epm.begin();it1!=bc_def_epm.end();it1++){
		map<string,BoundaryConditions> new_map;
		for (map<string,BoundaryConditions>::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
			if (it2->first==LEFT_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,-flow_velocity_left[it1->first.second]*ReturnQeff(perm)*delta_y);}
			if (it2->first==RIGHT_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,flow_velocity_right[it1->first.second]*ReturnQeff(perm)*delta_y);}
			if (it2->first==BOTTOM_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,-flow_velocity_bottom[it1->first.first]*ReturnQeff(perm)*delta_x);}
			if (it2->first==TOP_BORDER){new_map[it2->first]=BoundaryConditions(NEUMANN,flow_velocity_top[it1->first.first]*ReturnQeff(perm)*delta_x);}
		}
		new_bc_def_epm[it1->first]=new_map;
	}
	bc_def_epm=new_bc_def_epm;


	// Dirichlet condition at the top corner = reference value
	/*cout << "WARNING:MODIFICATION BOUNDARY CONDITIONS - Right corner of the top border, electric potential = 0V" << endl;
	//cout << "WARNING:MODIFICATION BOUNDARY CONDITIONS - Middle of the domain, electric potential = 0V" << endl;
	if ((Nx-1)*0.5!=std::floor((Nx-1)*0.5)){cout << "WARNING: problem in boundary conditions" << endl;}
	pair<double,double> middle_top=make_pair<double,double>((Nx-1),(Ny-1));
	map<std::string,BoundaryConditions> bc_map_top=bc_def_epm[middle_top];
	bc_map_top[TOP_BORDER]=BoundaryConditions(DIRICHLET,0);
	bc_def_epm[middle_top]=bc_map_top;*/

	source_terms_epm=source_terms_epm_;

	// 2. DFN domain definition
	bc_map=ReturnBCMapSPDFN(net_mesh,bc_map_current);
	/*cout << "MODIF boundary conditions SP DFN: center set to 0V" << endl;
	int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0,0.5*domain.domain_size_y()),"warning");
	bc_map[node_index1]=BoundaryConditions(DIRICHLET,0);*/

	// Division of the fractured domain in subnetworks
	subnetwork_map=DDPNetworkMeshes(net_mesh,Nx,Ny);
	nb_nodes_fract=ReturnNbNodes(subnetwork_map);
}

// return boundary conditions for SP electric potential in DFN
BoundaryConditionsDFN ReturnBCMapSPDFN(NetworkMeshes net_mesh,BoundaryConditionsDef bc_map_current){
	// DFN boundary conditions
	BoundaryConditionsDFN bc_map=ReturnBoundCondDFN(net_mesh.domain,bc_map_current,net_mesh.border_map,net_mesh.nodes_map);
	// compute bc from the flow velocities
	BoundaryConditionsDFN bc_map_new;
	for (BoundaryConditionsDFN::iterator it=bc_map.begin();it!=bc_map.end();it++){
		if (it->second.bc_type==NEUMANN){
			double value=net_mesh.ReturnAperture(it->first)*net_mesh.ReturnQeff(it->first)*net_mesh.ReturnFlowVelocityNormal(it->first);
			bc_map_new[it->first]=BoundaryConditions(NEUMANN,value);
		}
		else{bc_map_new[it->first]=bc_map[it->first];}
	}
	bc_map=bc_map_new;
	return bc_map;
}


ublas_matrix DDPModel::FMExchangeComputation(ublas_vector DFN_potential,ublas_matrix Matrix_potential){
	// Parameters and variables
	ublas_matrix exchange_matrix=InitializationMatrix(Nx,Ny);
	double alpha_block,porous_cond_block,coeff1,coeff2,coeff3,cum_pot_fract,exchange,matrix_pot,cum_length;
	pair<int,int> block_indices;
	// Exchange computation at the block scale (corresponding to each subnetwork)
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		block_indices=return_indices(it1->first,Ny);
		porous_cond_block=porous_cond(block_indices.first,block_indices.second);
		alpha_block=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,it1->second);
		matrix_pot=Matrix_potential(block_indices.first,block_indices.second);
		// Integration over the fractures included in the block
		cum_length=0;
		for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
			CumulatePotFractCoeff(it2->ReturnLength(),alpha_block/it2->conductivity,coeff1,coeff2,coeff3);
			cum_pot_fract=coeff1*DFN_potential[it2->p_ori.index]+coeff2*DFN_potential[it2->p_tar.index]+coeff3*matrix_pot;
			exchange=alpha_block*(cum_pot_fract-matrix_pot*it2->ReturnLength());
			exchange_matrix(block_indices.first,block_indices.second)+=exchange;
			cum_length+=it2->ReturnLength();
		}
		if (cum_length!=0){
			//exchange_matrix(block_indices.first,block_indices.second)=exchange_matrix(block_indices.first,block_indices.second)/cum_length;
		}
	}
	return exchange_matrix;
}

void print_subnetwork(SubNetworkMap subnetwork_map){
	for (SubNetworkMap::iterator it=subnetwork_map.begin();it!=subnetwork_map.end();it++){
		it->second.print_DFN();
	}
}

void ComputeSourceTermFromFlowDDP(Parameters param,DDPModel ddp_model,NetworkMeshes fracture_network,ublas_matrix flow_velocity_x,ublas_matrix flow_velocity_y,
		map<int,double> flow_velocity_left,map<int,double> flow_velocity_bottom,SourceTermDFN & source_term_DFN,SourceTermsEPM & source_term_EPM){
	string option=param.simu_param.model_option;
	// compute the source terms
	source_term_DFN=fracture_network.ComputeSourceTermFromFlow(option,param.files_param.input_path);
	source_term_EPM=ComputeSourceTermFromFlowEPM1(param,flow_velocity_x,flow_velocity_y,flow_velocity_left,flow_velocity_bottom);
	//source_term_EPM=ComputeSourceTermFromFlowEPM2(param,ddp_model.subnetwork_map,flow_velocity_x,flow_velocity_y,flow_velocity_left,flow_velocity_bottom);
}

void ComputeHydroPotentialSP(Parameters param,Domain domain,NetworkMeshes fracture_network){
	bool option_hydro=true,option_SP=true,option_SP_BC=true;
	cout << "HYDRO" << endl;
	SourceTermDFN source_term_DFN;SourceTermsEPM source_term_EPM;
	ublas_matrix flow_velocity_x,flow_velocity_y;map<int,double> flow_velocity_left,flow_velocity_bottom;
	// Flow velocity computation and related source term for electric potential computation
	ublas_vector DFN_hydraulic_head;ublas_matrix matrix_hydraulic_head;
	pair<int,int> final_elec_cells;
	DDPModel ddp_model_hydro(param,domain,fracture_network,final_elec_cells,option_hydro);
	// compute the hydraulic head in the fractures and matrix
	ddp_model_hydro.ComputePotential(DFN_hydraulic_head,matrix_hydraulic_head,option_SP,option_hydro);
	ddp_model_hydro.matrix_hydro_head=matrix_hydraulic_head;
	// compute the flow velocity in the fractures and matrix
	fracture_network.EvaluateFlowVelocities(DFN_hydraulic_head);
	//ddp_model_hydro.EvaluateFlowVelocitiesDDPDFN(DFN_hydraulic_head,matrix_hydraulic_head);
	FlowVelocityComputationEPM(param,matrix_hydraulic_head,ddp_model_hydro.porous_cond_hydro,ddp_model_hydro.bc_def_epm,flow_velocity_x,flow_velocity_y,flow_velocity_left,flow_velocity_bottom);
	// compute the source term for self-polarization
	ComputeSourceTermFromFlowDDP(param,ddp_model_hydro,fracture_network,flow_velocity_x,flow_velocity_y,flow_velocity_left,flow_velocity_bottom,source_term_DFN,source_term_EPM);

	// 3. Electrical potential computation
	cout << "SP" << endl;
	option_hydro=false;
	ublas_vector DFN_potential;ublas_matrix matrix_potential;
	map<string,map<int,double> > flow_velocity_borders=ReturnBoundaryConditionsElec(param.simu_param.bc_map,flow_velocity_x,flow_velocity_y,flow_velocity_left,flow_velocity_bottom);
	DDPModel ddp_model(param,domain,fracture_network,flow_velocity_borders);

	if (ddp_model.source_terms_dfn.size()>0||ddp_model.source_terms_epm.size()>0){cout << "WARNING: EXISTING SOURCE TERMS ARE DELETED" << endl;}
	ddp_model.source_terms_dfn=source_term_DFN;
	ddp_model.source_terms_epm=source_term_EPM;
	ddp_model.vector_hydro_head=DFN_hydraulic_head;
	ddp_model.matrix_hydro_head=matrix_hydraulic_head;
	ddp_model.ComputePotential(DFN_potential,matrix_potential,option_SP,option_hydro,option_SP_BC);

	cout << "WRITING RESULTS: " << endl;
	Results res1(param.files_param.output_path+param.files_param.output_file1,fracture_network,DFN_hydraulic_head);
	Results res2(param.files_param.output_path+param.files_param.output_file3,matrix_hydraulic_head);
	Results res3(param.files_param.output_path+param.files_param.output_file2,fracture_network,DFN_potential);
	Results res4(param.files_param.output_path+param.files_param.output_file4,matrix_potential);
	/*Results res5(param.files_param.output_path+param.files_param.output_file5,ddp_model.subnetwork_map,DFN_hydraulic_head,ddp_model.delta_x,ddp_model.Ny);
	Results res6(param.files_param.output_path+param.files_param.output_file6,ddp_model.subnetwork_map,DFN_potential,ddp_model.delta_x,ddp_model.Ny);*/
}


void DDPModel::EvaluateFlowVelocitiesDDPDFN(ublas_vector DFN_potential,ublas_matrix Matrix_potential){
	// Parameters and variables
	double alpha_block_hydro,porous_cond_block,coeff1,coeff2,coeff3,der_head_fract,matrix_pot;
	pair<int,int> block_indices;
	// Exchange computation at the block scale (corresponding to each subnetwork)
	for (int i=0;i<subnetwork_map.size();i++){
		NetworkMeshes current_network=subnetwork_map[i];
		block_indices=return_indices(i,Ny);
		porous_cond_block=porous_cond_hydro(block_indices.first,block_indices.second);
		alpha_block_hydro=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,current_network);
		matrix_pot=Matrix_potential(block_indices.first,block_indices.second);
		vector<FractureMesh> current_fract_mesh=current_network.meshes;
		for (int j=0;j<current_fract_mesh.size();j++){
			ReturnDerivativeCoeffFull(0,current_fract_mesh[j].ReturnLength(),alpha_block_hydro/current_fract_mesh[j].ReturnConductance(),coeff1,coeff2,coeff3);
			der_head_fract=coeff1*DFN_potential[current_fract_mesh[j].p_ori.index]+coeff2*DFN_potential[current_fract_mesh[j].p_tar.index]+coeff3*matrix_pot;
			current_fract_mesh[j].velocity=-current_fract_mesh[j].ReturnConductance()*der_head_fract;
		}
	}
}




