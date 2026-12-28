/*
 * DDPStudies.cpp
 *
 *  Created on: Apr 29, 2013
 *      Author: delphineroubinet
 */

#include "DDPStudies.h"
#include "DDPModel.h"
#include "../Utilitaries/Geometry/scale.h"
#include "../InputOutput/Results.h"
#include "../Utilitaries/Storage/Structures.h"
#include "../Utilitaries/Storage/UtilitaryStorage.h"
#include "../Utilitaries/Math/Operations.h"
#include "DDPDFNFunctions.h"
#include "../InputOutput/Results.h"
#include "ExchangeFunctions.h"
#include "../DFNModel/DFNGeneration.h"

using namespace std;

EPMDFNVisu PotentialComputationDDP(Parameters param,Domain domain,double min_visu,double max_visu,bool option_SP,bool option_hydro,bool option_BC,pair<int,int> & final_elec_cells){

	// DFN definition
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);

	// Potential computation
	ublas_vector DFN_potential;ublas_matrix matrix_potential;
	DDPModel ddp_model(param,domain,net_mesh,final_elec_cells);
	// Steady-state simulation
	ddp_model.ComputePotential(DFN_potential,matrix_potential,option_SP,option_hydro,option_BC);

	return EPMDFNVisu(net_mesh.domain.domain_size_x(),net_mesh.domain.domain_size_y(),ddp_model.subnetwork_map,DFN_potential,matrix_potential,param.domain_param.mat_cond,ddp_model.AlphaBlock,min_visu,max_visu);
}

EPMDFNVisu PotentialComputationDDP(Parameters param,Domain domain,double min_visu,double max_visu){

	// DFN definition
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);

	// Potential computation
	ublas_vector DFN_potential;ublas_matrix matrix_potential;
	DDPModel ddp_model(param,domain,net_mesh);
	// Steady-state simulation
	ddp_model.ComputePotential(DFN_potential,matrix_potential);

	return EPMDFNVisu(net_mesh.domain.domain_size_x(),net_mesh.domain.domain_size_y(),ddp_model.subnetwork_map,DFN_potential,matrix_potential,param.domain_param.mat_cond,ddp_model.AlphaBlock,min_visu,max_visu);
}

// Current density in the x-direction
void FlowComputationDDP(Parameters param,Domain domain){


	// DFN definition
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option,"intersection");

	// Potential computation
	ublas_vector DFN_potential;ublas_matrix matrix_potential;
	DDPModel ddp_model(param,domain,net_mesh);
	// Steady-state simulation
	ddp_model.ComputePotential(DFN_potential,matrix_potential);

	//print_vector(DFN_potential);

	// 0. Parameters
	int Nx=ddp_model.Nx,Ny=ddp_model.Ny;
	double delta_x=ddp_model.delta_x,delta_y=ddp_model.delta_y;
	ublas_matrix porous_cond=ddp_model.porous_cond;

	// 1. Computation of the electric current flow (or current density A/m2) occurring between the matrix blocks
	ublas_matrix dens_current_matx(Nx-1,Ny);
	for (int i=0;i<Nx-1;i++){
		for (int j=0;j<Ny;j++){
			dens_current_matx(i,j)=ComputeFMFlowMesh(porous_cond,matrix_potential,i,j,i+1,j,delta_x);
		}
	}

	// 2. Computation of the x-component of the current density in fractures intersecting matrix blocks
	pair<double,double> block_indices;double current_dens,aper_proj;
	for (SubNetworkMap::iterator it1=ddp_model.subnetwork_map.begin();it1!=ddp_model.subnetwork_map.end();it1++){
		block_indices=return_indices(it1->first,Ny);
		double porous_cond_block=porous_cond(block_indices.first,block_indices.second);
		double pot_mat=matrix_potential(block_indices.first,block_indices.second);
		if (block_indices.first<Nx-1){
			for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
				if (it1->second.domain.ReturnBorder(it2->p_ori.p)==RIGHT_BORDER){

					current_dens=MetricElecFlow(it2->conductivity,DFN_potential(it2->p_ori.index),DFN_potential(it2->p_tar.index),it2->ReturnLength());
					//cout << current_dens << endl;

					/*double coeff=it2->conductivity;
					double L=it2->ReturnLength();
					int index1=it2->p_ori.index,index2=it2->p_tar.index;
					double alpha_block=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,it1->second);
					double k_fract=alpha_block/it2->conductivity;
					double a1,a2,a3;
					ReturnDerivativeCoeffFull(0,L,k_fract,a1,a2,a3);
					current_dens=-coeff*(a1*DFN_potential(it2->p_ori.index)+a2*DFN_potential(it2->p_tar.index)+a3*pot_mat);

					cout << current_dens << endl;*/

					aper_proj=it2->aperture/cos(it2->ReturnAngle());
					dens_current_matx(block_indices.first,block_indices.second)=(dens_current_matx(block_indices.first,block_indices.second)*(delta_y-aper_proj)+current_dens*it2->aperture)/delta_y;
				}
				if (it1->second.domain.ReturnBorder(it2->p_tar.p)==RIGHT_BORDER){

					current_dens=MetricElecFlow(it2->conductivity,DFN_potential(it2->p_tar.index),DFN_potential(it2->p_ori.index),it2->ReturnLength());
					//cout << current_dens << endl;

					/*double coeff=it2->conductivity;
					double L=it2->ReturnLength();
					int index1=it2->p_ori.index,index2=it2->p_tar.index;
					double alpha_block=ReturnAlphaBlock(porous_cond_block,delta_x,delta_y,it1->second);
					double k_fract=alpha_block/it2->conductivity;
					double a1,a2,a3;
					ReturnDerivativeCoeffFull(L,L,k_fract,a1,a2,a3);
					current_dens=-coeff*(a1*DFN_potential(it2->p_ori.index)+a2*DFN_potential(it2->p_tar.index)+a3*pot_mat);

					cout << current_dens << endl;*/

					aper_proj=it2->aperture/cos(it2->ReturnAngle());
					dens_current_matx(block_indices.first,block_indices.second)=(dens_current_matx(block_indices.first,block_indices.second)*(delta_y-aper_proj)+current_dens*it2->aperture)/delta_y;
				}
			}
		}
	}

	Results res(param.files_param.output_path+param.files_param.output_file1,dens_current_matx);

}

double ComputeFMFlowMesh(ublas_matrix porous_cond,ublas_matrix potential,int indexx1,int indexy1,int indexx2,int indexy2,double delta){
	double cond1=porous_cond(indexx1,indexy1),cond2=porous_cond(indexx2,indexy2);
	double pot1=potential(indexx1,indexy1),pot2=potential(indexx2,indexy2);
	return Harmonic_Mean(cond1,cond2)*(pot1-pot2)/delta;
}

void ConductivityPlotDDP(Parameters param,Domain domain){
	// logarithm discretization of the matrix conductivity
	int N_sigma=11;
	double sigma_min=1e-12,sigma_max=1e-2,current_sigma;
	scale sigma_m_scale(sigma_min,sigma_max,N_sigma,1);
	vector<double> sigma_m_values=sigma_m_scale.scale_vector();
	ublas_matrix matrix_potential;ublas_vector potential_dfn;
	double output_fract_surf,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	map<double,double> eq_cond;
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
	double sigma_f=net_mesh.meshes[0].conductivity;
	for (int i=0;i<N_sigma;i++){
		cout << i << "/" << N_sigma << endl;
		current_sigma=sigma_m_values[i];
		param.domain_param.mat_cond=current_sigma;
		// Discrete dual-porosity model definition
		DDPModel ddp_model(param,domain,net_mesh);
		// Potential computation
		ddp_model.ComputePotential(potential_dfn,matrix_potential);
		// Flow computation
		flow=TotalElectricCurrentDFN(param,net_mesh,potential_dfn,ddp_model.bc_map,output_fract_surf);
		// TO MODIFZY: assume a homogeneous conductivity in the matrix part
		flow+=TotalElectricCurrentEPM(param,matrix_potential,ddp_model.porous_cond,RIGHT_BORDER)/Lx*(Lx-output_fract_surf);
		//flow+=TotalElectricCurrentEPM(param,matrix_potential,RIGHT_BORDER);
		//eq_cond[current_sigma/sigma_f]=flow/Lx*Ly/pot_diff;
		eq_cond[current_sigma]=flow/Lx*Ly/pot_diff;
	}
	string output_file=param.files_param.output_path+param.files_param.output_file1;
	Results results(output_file,eq_cond);
}

// Study of effective electrical properties related to the Archie's law for parallel fractures
void ArchieDDP1(Parameters param,Domain domain){

	// 1. PARAMETERS
	// 1.0. Computation parameters
	ublas_matrix matrix_potential;ublas_vector potential_dfn;
	double output_fract_surf=0,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	double eq_cond,phif,porosity_total,cond_fract=1;
	cout << "Fracture (and fluid) electrical conductivity set to 1 S/m" << endl;
	// 1.1. Matrix porosity range
	int N_porosity=11;
	double porosity_min=1e-5,porosity_max=0.3;
	scale porosity_matrix_scale(porosity_min,porosity_max,N_porosity,1);
	vector<double> matrix_porosity=porosity_matrix_scale.scale_vector();

	// Loop on the different fracture aperture
	vector<double> fract_apert;fract_apert.push_back(0);fract_apert.push_back(1e-5);fract_apert.push_back(1e-4);fract_apert.push_back(1e-3);
	for (int i=0;i<fract_apert.size();i++){
		cout << "aperture = " << fract_apert[i] << endl;
		map<double,double> res;
		// Network definition
		NetworkMeshes net_mesh;
		if (fract_apert[i]>0){
			net_mesh=NetworkMeshes(domain,param,param.simu_param.simu_option,"intersection");
			net_mesh.ChangeApertureFract(fract_apert[i]);
		}
		else{net_mesh.domain=domain;}
		// Loop on the matrix porosity
		for (int j=0;j<N_porosity;j++){
			param.domain_param.mat_cond=cond_fract*pow(matrix_porosity[j],2);
			// Discrete dual-porosity model definition
			DDPModel ddp_model(param,domain,net_mesh);
			// Potential computation
			ddp_model.ComputePotential(potential_dfn,matrix_potential);
			// Flow computation
			flow=TotalElectricCurrentDFN(param,net_mesh,potential_dfn,ddp_model.bc_map,output_fract_surf);
			flow+=TotalElectricCurrentEPM(param,matrix_potential,ddp_model.porous_cond,RIGHT_BORDER)/Lx*(Lx-output_fract_surf);
			eq_cond=flow/Lx*Ly/pot_diff;
			phif=net_mesh.ReturnPorosity();
			porosity_total=phif+matrix_porosity[j]*(1-phif);
			res[porosity_total]=eq_cond/cond_fract;
		}

		ostringstream ss;
		ss << fract_apert[i];
		string file_name="simu"+ss.str()+".txt";
		string output_file=param.files_param.output_path+file_name;
		Results results(output_file,res);
	}
}

// Study of effective electrical properties related to the Archie's law for complex fractured media with stochastic simulations
void ArchieDDP2(Parameters param,Domain domain){

	string option="power_law";//"uniform" or "power_law"
	// Variables
	ublas_matrix matrix_potential;ublas_vector potential_dfn;
	double output_fract_surf,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	double eq_cond;

	// Fracture network properties
	// General properties
	double cond_fract=1,aperture=1e-4,Lmin=1e-2,Lmax=-1,a=-1;

	vector<double> a_vect,Lmax_vect;
	if (option=="uniform"){
		a_vect.push_back(-1);
		Lmax_vect.push_back(1);Lmax_vect.push_back(0.5);Lmax_vect.push_back(0.2);Lmax_vect.push_back(0.1);Lmax_vect.push_back(0.05);
	}
	else if (option=="power_law"){
		//a_vect.push_back(1.5);a_vect.push_back(2);a_vect.push_back(2.5);a_vect.push_back(3);
		a_vect.push_back(3.5);
		Lmax_vect.push_back(-1);
	}
	else{cout << "option not implemented" << endl;}

	cout << "Fracture (and fluid) electrical conductivity set to " << cond_fract << " S/m" << endl;
	cout << "Fracture aperture set to " << aperture << " m" << endl;
	cout << "Minimum and maximum length of the fractures are set to " << Lmin << " m and " << Lmax << " m, respectively" << endl;

	// Matrix properties
	double porosity_matrix=5e-3,porosity_fract=0,porosity_total=0,current_perc_param=0;
	param.domain_param.mat_cond=cond_fract*pow(porosity_matrix,2.);
	vector<int> N_blocks;N_blocks.push_back(11);N_blocks.push_back(21);//N_blocks.push_back(51);

	// Fracture network properties
	int seed,nb_seed=100;

	// Simulations
	for (int i=0;i<(int)(Lmax_vect.size());i++){
		Lmax=Lmax_vect[i];
		cout << "Lmax = " << Lmax << endl;

		for (int m=0;m<(int)(a_vect.size());m++){
			a=a_vect[m];
			cout << "a = " << a << endl;
			seed=0;

			for (int k=1;k<=nb_seed;k++){
				NetworkMeshes net_mesh_init,net_mesh_backbone;net_mesh_init.domain=domain;net_mesh_backbone.domain=domain;
				vector<map<double,double> > vect_res;
				vector<double> perc_param_vect;perc_param_vect.push_back(0);perc_param_vect.push_back(6);//perc_param_vect.push_back(12);perc_param_vect.push_back(18);

				while (net_mesh_backbone.meshes.size()==0||!net_mesh_backbone.connected(param)){
					seed++;
					cout << "seed = " << seed << endl;
					srand(seed);
					NetworkMeshes net_mesh_current;net_mesh_current.domain=domain;
					cout << "Fracture network update with perc_param = " << perc_param_vect[1] << endl;
					current_perc_param=UpdateDFNGenerationRandomWithIntersections(net_mesh_current,a,aperture,cond_fract,Lmin,Lmax,perc_param_vect[0],perc_param_vect[1]);
					net_mesh_init=net_mesh_current;
					cout << "Backbone determination" << endl;
					net_mesh_backbone=net_mesh_init.return_backbone(param,EPSILON);
				}

				cout << "Final percolation parameter = " << current_perc_param << endl;
				cout << "DDP potential computation with " << net_mesh_backbone.meshes.size() << " fractures" << endl;

				for (int n_block=0;n_block<(int)(N_blocks.size());n_block++){
					map<double,double> res;
					cout << "DDP simulations with n_block = " << N_blocks[n_block] << endl;
					param.simu_param.DDP_param.Nx=N_blocks[n_block];param.simu_param.DDP_param.Ny=N_blocks[n_block];
					param.simu_param.EPM_param.Nx=N_blocks[n_block];param.simu_param.EPM_param.Ny=N_blocks[n_block];
					DDPModel ddp_model(param,domain,net_mesh_backbone);
					ddp_model.ComputePotential(potential_dfn,matrix_potential);

					flow=TotalElectricCurrentDFN(param,net_mesh_backbone,potential_dfn,ddp_model.bc_map,output_fract_surf);
					flow+=TotalElectricCurrentEPM(param,matrix_potential,ddp_model.porous_cond,RIGHT_BORDER)/Lx*(Lx-output_fract_surf);
					eq_cond=flow/Lx*Ly/pot_diff;
					porosity_fract=net_mesh_backbone.ReturnPorosity();
					porosity_total=porosity_fract+porosity_matrix*(1-porosity_fract);
					res[porosity_total]=eq_cond/cond_fract;
					vect_res.push_back(res);
				}

				for (int j=1;j<(int)(perc_param_vect.size())-1;j++){
					cout << "Fracture network update with perc_param = " << perc_param_vect[j+1] << endl;
					perc_param_vect[j]=current_perc_param;
					current_perc_param=UpdateDFNGenerationRandomWithIntersections(net_mesh_init,a,aperture,cond_fract,Lmin,Lmax,perc_param_vect[j],perc_param_vect[j+1]);
					cout << "Final percolation parameter = " << current_perc_param << endl;

					cout << "Backbone determination" << endl;
					net_mesh_backbone=net_mesh_init.return_backbone(param,EPSILON);

					cout << "DDP potential computation with " << net_mesh_backbone.meshes.size() << " fractures" << endl;

					for (int n_block=0;n_block<(int)(N_blocks.size());n_block++){
						map<double,double> res_current;
						cout << "DDP simulations with n_block = " << N_blocks[n_block] << endl;
						param.simu_param.DDP_param.Nx=N_blocks[n_block];param.simu_param.DDP_param.Ny=N_blocks[n_block];
						param.simu_param.EPM_param.Nx=N_blocks[n_block];param.simu_param.EPM_param.Ny=N_blocks[n_block];
						DDPModel ddp_model(param,domain,net_mesh_backbone);
						ddp_model.ComputePotential(potential_dfn,matrix_potential);

						flow=TotalElectricCurrentDFN(param,net_mesh_backbone,potential_dfn,ddp_model.bc_map,output_fract_surf);
						flow+=TotalElectricCurrentEPM(param,matrix_potential,ddp_model.porous_cond,RIGHT_BORDER)/Lx*(Lx-output_fract_surf);
						eq_cond=flow/Lx*Ly/pot_diff;
						porosity_fract=net_mesh_backbone.ReturnPorosity();
						porosity_total=porosity_fract+porosity_matrix*(1-porosity_fract);

						res_current=vect_res[n_block];
						res_current[porosity_total]=eq_cond/cond_fract;
						vect_res[n_block]=res_current;
					}
				}

				// Output
				string output_file;
				for (int n_block=0;n_block<(int)(N_blocks.size());n_block++){
					ostringstream ss1,ss2; ss1 << k;
					ostringstream ss3; ss3 << N_blocks[n_block];
					if (option=="uniform"){
						ss2 << Lmax;
						output_file=param.files_param.output_path+"N="+ss3.str()+"/Simu"+ss1.str()+"/Uniform_Lmax"+ss2.str()+".txt";
					}
					else if (option=="power_law"){
						ss2 << a;
						output_file=param.files_param.output_path+"N="+ss3.str()+"/Simu"+ss1.str()+"/PowerLaw_a"+ss2.str()+".txt";
					}
					Results results(output_file,vect_res[n_block]);
				}
			}
		}
	}
}


// to keep all the results, even the unconnected networks in order to simulate different seeds separately
// Study of effective electrical properties related to the Archie's law for complex fractured media with stochastic simulations
void ArchieDDP3(Parameters param,Domain domain,DFNVisu& fracture_network){

	string option="power_law";//"uniform" or "power_law"
	// Variables
	ublas_matrix matrix_potential;ublas_vector potential_dfn;
	double output_fract_surf,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	double eq_cond;

	// Fracture network properties
	// General properties
	double cond_fract=1,aperture=1e-4,Lmin=1e-2,Lmax=-1,a=-1;

	vector<double> a_vect,Lmax_vect;
	if (option=="uniform"){
		a_vect.push_back(-1);
		//Lmax_vect.push_back(1);Lmax_vect.push_back(0.5);Lmax_vect.push_back(0.2);Lmax_vect.push_back(0.1);Lmax_vect.push_back(0.05);
		Lmax_vect.push_back(0.05);
	}
	else if (option=="power_law"){
		//a_vect.push_back(1.5);a_vect.push_back(2);a_vect.push_back(2.5);a_vect.push_back(3);a_vect.push_back(3.5);
		a_vect.push_back(1.5);
		Lmax_vect.push_back(-1);
	}
	else{cout << "option not implemented" << endl;}

	cout << "Fracture (and fluid) electrical conductivity set to " << cond_fract << " S/m" << endl;
	cout << "Fracture aperture set to " << aperture << " m" << endl;
	cout << "Minimum and maximum length of the fractures are set to " << Lmin << " m and " << Lmax << " m, respectively" << endl;

	// Matrix properties
	double porosity_matrix=5e-3,porosity_fract=0,init_perc_param=0,current_perc_param=0;
	param.domain_param.mat_cond=cond_fract*pow(porosity_matrix,2);
	vector<int> N_blocks; N_blocks.push_back(21);
	vector<double> random_values,new_random_values;

	vector<double> perc_param_inc;perc_param_inc.push_back(1);perc_param_inc.push_back(0.1);perc_param_inc.push_back(1e-2);perc_param_inc.push_back(1e-3);

	// Fracture network properties
	int seed=0,nb_seed=1;

	// Simulations
	for (int k=1;k<=nb_seed;k++){
		seed++;
		cout << "seed = " << seed << endl;

		for (int i=0;i<(int)(Lmax_vect.size());i++){
			srand(seed);
			Lmax=Lmax_vect[i];
			cout << "Lmax = " << Lmax << endl;

			for (int m=0;m<(int)(a_vect.size());m++){
				a=a_vect[m];
				cout << "a = " << a << endl;

				NetworkMeshes net_mesh_init,net_mesh_current,net_mesh_backbone;net_mesh_init.domain=domain;net_mesh_current.domain=domain;net_mesh_backbone.domain=domain;
				vector<vector<double> > porosity_total_block,res_vect_block;

				// First iteration for defining the percolation threshold with an increase of 1
				current_perc_param=0;random_values.clear();new_random_values.clear();
				for (int p=0;p<(int)(perc_param_inc.size());p++){
					cout << "perc_param_inc = " << perc_param_inc[p] << endl;
					random_values=new_random_values;
					while (net_mesh_backbone.meshes.size()==0||!net_mesh_backbone.connected(param)){
						init_perc_param=current_perc_param;
						net_mesh_current=net_mesh_init;
						current_perc_param=current_perc_param+perc_param_inc[p];
						new_random_values.clear();
						current_perc_param=UpdateDFNGenerationRandomWithIntersectionsWithRandomValues(net_mesh_init,a,aperture,cond_fract,Lmin,Lmax,init_perc_param,current_perc_param,random_values,new_random_values);
						net_mesh_backbone=net_mesh_init.return_backbone(param,EPSILON);
					}
					net_mesh_init=net_mesh_current;current_perc_param=init_perc_param;
					net_mesh_backbone=net_mesh_init.return_backbone(param,EPSILON);
					new_random_values.insert(new_random_values.end(),random_values.begin(),random_values.end());
				}
				cout << "Addition of the last fractures before percolation" << endl;
				current_perc_param=init_perc_param+UpdateDFNGenerationRandomWithIntersectionsThresholdWithRandomValues(net_mesh_init,param,a,aperture,cond_fract,Lmin,Lmax,new_random_values);

				cout << "Backbone determination" << endl;
				net_mesh_backbone=net_mesh_init.return_backbone(param,EPSILON);

				cout << "Final percolation parameter = " << current_perc_param << endl;
				cout << "DDP potential computation with " << net_mesh_backbone.meshes.size() << " fractures" << endl;

				cout << "COMPUTATION OF THE RESULTS IS COMMENTED IN ORDER TO DISPLAY THE GENERATED FRACTURE NETWORK" << endl;
				/*for (int n_block=0;n_block<(int)(N_blocks.size());n_block++){
					vector<double> porosity_vect;vector<double> res_vect;
					cout << "DDP simulations with n_block = " << N_blocks[n_block] << endl;
					param.simu_param.DDP_param.Nx=N_blocks[n_block];param.simu_param.DDP_param.Ny=N_blocks[n_block];
					param.simu_param.EPM_param.Nx=N_blocks[n_block];param.simu_param.EPM_param.Ny=N_blocks[n_block];
					DDPModel ddp_model(param,domain,net_mesh_backbone);
					ddp_model.ComputePotential(potential_dfn,matrix_potential);

					flow=TotalElectricCurrentDFN(param,net_mesh_backbone,potential_dfn,ddp_model.bc_map,output_fract_surf);
					flow+=TotalElectricCurrentEPM(param,matrix_potential,ddp_model.porous_cond,RIGHT_BORDER)/Lx*(Lx-output_fract_surf);
					eq_cond=flow/Lx*Ly/pot_diff;
					porosity_fract=net_mesh_backbone.ReturnPorosity();
					porosity_vect.push_back(porosity_fract+porosity_matrix*(1-porosity_fract));
					res_vect.push_back(eq_cond/cond_fract);
					porosity_total_block.push_back(porosity_vect);
					res_vect_block.push_back(res_vect);
				}

				// Output
				string output_file;
				for (int n_block=0;n_block<(int)(N_blocks.size());n_block++){
					ostringstream ss1,ss2; ss1 << seed;
					ostringstream ss3; ss3 << N_blocks[n_block];
					if (option=="uniform"){
						ss2 << Lmax;
						output_file=param.files_param.output_path+"N="+ss3.str()+"/Simu"+ss1.str()+"/Uniform_Lmax"+ss2.str()+".txt";
					}
					else if (option=="power_law"){
						ss2 << a;
						output_file=param.files_param.output_path+"N="+ss3.str()+"/Simu"+ss1.str()+"/PowerLaw_a"+ss2.str()+".txt";
					}
					Results results(output_file,porosity_total_block[n_block],res_vect_block[n_block]);
				}*/

				fracture_network.net_mesh=net_mesh_backbone;
			}
		}
	}
}


void ExchangeCoeffBlockScale(EPMSystem epm_model,ublas_matrix potential,double alpha,double& FMExchange_num,double& FMExchange_ddp){

	// Loop on the meshes corresponding to projected fractures
	vector<pair<int,int> > fract_indices=epm_model.fract_indices;

	if (fract_indices.size()==0){
		//cout << "NO  FRACTURES" << endl;
		FMExchange_num=0;
		FMExchange_ddp=0;
		return;
	}

	// Computation of the averaged matrix potential in each block
	double MatrixPotBlock=0;
	int nb_fract_pot=fract_indices.size();
	int nb_matrix_pot=potential.size1()*potential.size2()-nb_fract_pot;
	for (int i=0;i<potential.size1();i++){
		for (int j=0;j<potential.size2();j++){
			if (!exist_in_vector(fract_indices,make_pair(i,j))){
				MatrixPotBlock+=potential(i,j);
			}
		}
	}
	MatrixPotBlock=MatrixPotBlock/nb_matrix_pot;

	double delta_x=epm_model.delta_x,delta_y=epm_model.delta_y;
	int Nx=epm_model.Nx,Ny=epm_model.Ny;double fm_flow=0,fm_flow_ddp=0;double cumul_length=0;
	FMExchange_num=0;FMExchange_ddp=0;

	for (vector<pair<int,int> >::iterator it=fract_indices.begin();it!=fract_indices.end();it++){
		// 1.3.1. Computation of the exchange with the surrounding matrix meshes
		// Check if the surrounding meshes are matrix meshes
		if (it->first>0&&!exist_in_vector(fract_indices,make_pair(it->first-1,it->second))){
			fm_flow+=ComputeFMFlowMesh(epm_model,potential,it->first,it->second,it->first-1,it->second,delta_x)*delta_y;
			cumul_length+=delta_y;
			fm_flow_ddp+=alpha*(potential(it->first,it->second)-MatrixPotBlock)*delta_y;

		}
		if (it->first<Nx&&!exist_in_vector(fract_indices,make_pair(it->first+1,it->second))){
			fm_flow+=ComputeFMFlowMesh(epm_model,potential,it->first,it->second,it->first+1,it->second,delta_x)*delta_y;
			cumul_length+=delta_y;
			fm_flow_ddp+=alpha*(potential(it->first,it->second)-MatrixPotBlock)*delta_y;

		}
		if (it->second>0&&!exist_in_vector(fract_indices,make_pair(it->first,it->second-1))){
			fm_flow+=ComputeFMFlowMesh(epm_model,potential,it->first,it->second,it->first,it->second-1,delta_y)*delta_x;
			cumul_length+=delta_x;
			fm_flow_ddp+=alpha*(potential(it->first,it->second)-MatrixPotBlock)*delta_x;

		}
		if (it->second<Ny&&!exist_in_vector(fract_indices,make_pair(it->first,it->second+1))){
			fm_flow+=ComputeFMFlowMesh(epm_model,potential,it->first,it->second,it->first,it->second+1,delta_y)*delta_x;
			cumul_length+=delta_x;
			fm_flow_ddp+=alpha*(potential(it->first,it->second)-MatrixPotBlock)*delta_x;

		}
	}
	FMExchange_num=fm_flow/cumul_length;
	FMExchange_ddp=fm_flow_ddp/cumul_length;

}

double ComputeFMFlowMesh(EPMSystem epd_model,ublas_matrix potential,int indexx1,int indexy1,int indexx2,int indexy2,double delta){
	double cond1=epd_model.porous_cond(indexx1,indexy1),cond2=epd_model.porous_cond(indexx2,indexy2);
	double pot1=potential(indexx1,indexy1),pot2=potential(indexx2,indexy2);
	return Harmonic_Mean(cond1,cond2)*(pot1-pot2)/delta;
}

void ExchangeStudy(Parameters param,Domain domain,int nb_div,int nb_seed){

		// 1. Parameters and variables of the study
		int nb_blocks=2;	// number of blocks for each division
		double alpha_ddp;
		double cond_mat=param.domain_param.mat_cond;
		map<int,double> flow_num_div_init,flow_ddp_div_init;
		map<int,double> flow_map_num,flow_map_ddp,nb_block_map;
		int Nx_total=param.simu_param.EPM_param.Nx,Ny_total=param.simu_param.EPM_param.Ny;
		// Initialization
		for (int num_div=1;num_div<=nb_div;num_div++){
			flow_map_num[num_div]=0;
			flow_map_ddp[num_div]=0;
			if (num_div==1){
				nb_block_map[num_div]=num_div;
			}
			else{
				nb_block_map[num_div]=nb_block_map[num_div-1]*nb_blocks*nb_blocks;
			}
		}

		// 2. Loop on the number of generated domain (stochastic study)
		for (int num_simu=0;num_simu<nb_seed;num_simu++){

			cout << "num_simu=" << num_simu << endl;

			// 2.1 Definition of the initial domain and first computation
			// Update the seed for generation
			param.simu_param.DFN_param.seed=param.simu_param.DFN_param.seed+num_simu;
			// Definition of the domain
			map<int,Domain> init_domain; init_domain[0]=domain;
			// Define the fracture network
			NetworkMeshes net_mesh_init(domain,param,param.simu_param.simu_option);
			FracturesIntersectionGrid(Nx_total,Ny_total,net_mesh_init);
			SubNetworkMap init_net_mesh; init_net_mesh[0]=net_mesh_init;
			// Define the EPM system
			map<int,EPMSystem> init_epm_model;init_epm_model[0]=EPMSystem(param,domain,init_net_mesh[0],NO_INTERSECTION);

			// Potential computation on the whole domain
			init_epm_model[0].PotentialComputation();
			// Exchanged flow computation
			ComputationSumFMExchange(init_domain,init_net_mesh,init_epm_model,cond_mat,flow_num_div_init,flow_ddp_div_init);
			flow_map_num[1]=average_map(flow_num_div_init);
			flow_map_ddp[1]=average_map(flow_ddp_div_init);

			// 2.2. Loop on the division of the domain
			for (int num_div=2;num_div<=nb_div;num_div++){

				cout << "num_div=" << num_div << endl;

				// 2.2.1. New variables for each division
				map<int,Domain> new_domain_final,new_domain_current;
				SubNetworkMap new_net_mesh_final,new_net_mesh_current;
				map<int,EPMSystem> new_epm_model_final,new_epm_model_current;
				map<int,double> flow_num_div,flow_ddp_div,flow_ddp_div_bis;

				// 2.2.2. Loop on the initial subdomain
				for (SubNetworkMap::iterator it=init_net_mesh.begin();it!=init_net_mesh.end();it++){
					NetworkMeshes current_net_mesh=it->second;
					// 2.2.2.1. Division (or extraction) of the domain, network and potential
					new_domain_current=DefineSubDomains(init_domain[it->first],nb_blocks,nb_blocks);
					new_net_mesh_current=DefineSubNetwork(new_domain_current,current_net_mesh);
					new_epm_model_current=init_epm_model[it->first].DefineSubEPMFract(new_domain_current,new_net_mesh_current,cond_mat,NO_INTERSECTION);
					// 2.2.2.2. Computation of the averaged exchanged flow at the block scale
					ComputationSumFMExchange(new_domain_current,new_net_mesh_current,new_epm_model_current,cond_mat,flow_num_div,flow_ddp_div);
					// 2.2.2.3. Storage of the new domains for next iteration
					insert_map(new_domain_final,new_domain_current);
					insert_map(new_net_mesh_final,new_net_mesh_current);
					insert_map(new_epm_model_final,new_epm_model_current);
				}

				// 2.2.3. Update initial values
				init_domain=new_domain_final;
				init_net_mesh=new_net_mesh_final;
				init_epm_model=new_epm_model_final;

				// 2.2.4. Compute and store the averaged flow
				flow_map_num[num_div]=average_map(flow_num_div);
				flow_map_ddp[num_div]=average_map(flow_ddp_div);
			}
		}

		// Average over the number of simulation
		for (int num_div=1;num_div<=nb_div;num_div++){
			flow_map_num[num_div]=flow_map_num[num_div]/nb_seed;
			flow_map_ddp[num_div]=flow_map_ddp[num_div]/nb_seed;
		}

		// Write results in output files
		string output_file=param.files_param.output_path+param.files_param.output_file1,output_file1=param.files_param.output_path+param.files_param.output_file1;
		Results res(output_file,output_file1,flow_map_num,flow_map_ddp,nb_block_map);
}

/*void ExchangeStudy2(Parameters param,Domain domain){

	// 1. Parameters and variables of the study
	if (param.simu_param.DDP_param.Nx!=param.simu_param.DDP_param.Ny){
		cout << "WARNING in ExchangeStudy2: configuration not implemented" << endl;
	}
	int nb_block_max=param.simu_param.DDP_param.Nx;
	int nb_seed=param.simu_param.DDP_param.nb_seed;
	DDPModel ddp_model;SubNetworkMap subnetwork;map<int,Domain> subdomains;
	ublas_vector dfn_potential;ublas_matrix matrix_potential;
	ublas_matrix exchange_matrix;
	map<int,double> aver_exchange;
	for (int nb_blocks=2;nb_blocks<=nb_block_max;nb_blocks++){
		aver_exchange[nb_blocks*nb_blocks]=0;
	}
	double cond_mat=param.domain_param.mat_cond;

	// 2. Loop on the number of generated domain (stochastic study)
	for (int num_simu=0;num_simu<nb_seed;num_simu++){

		cout << "num_simu=" << num_simu << endl;

		// 2.1 Definition of the initial domain and first computation
		// Update the seed for generation
		param.simu_param.DFN_param.seed=param.simu_param.DFN_param.seed+num_simu;
		// Define the fracture network
		NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);

		// 2.2. Loop on the division of the domain
		for (int nb_blocks=2;nb_blocks<=nb_block_max;nb_blocks++){

			cout << "nb_block=" << nb_blocks << endl;

			// 2.2.1. Build the DDP model
			param.simu_param.DDP_param.Nx=nb_blocks;
			param.simu_param.DDP_param.Ny=nb_blocks;
			ddp_model=DDPModel(param,domain,net_mesh);

			cout << "WARNING Boundary conditions modification" << endl;
			for (SubNetworkMap::iterator it1=ddp_model.subnetwork_map.begin();it1!=ddp_model.subnetwork_map.end();it1++){
				for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
					ddp_model.bc_map[it2->p_ori.index]=BoundaryConditions(DIRICHLET,1);
				}
			}

			ddp_model.ComputePotential(dfn_potential,matrix_potential);

			// 2.2.2. Computation of the fracture-matrix exchange at the block scale
			exchange_matrix=ddp_model.FMExchangeComputation(dfn_potential,matrix_potential)/cond_mat;

			// 2.2.4. Averaged exchange over the number of blocks
			//aver_exchange[nb_blocks*nb_blocks]+=AveragedMatrix(exchange_matrix)/nb_seed;
			aver_exchange[nb_blocks*nb_blocks]+=max_matrix(exchange_matrix)/nb_seed;

		}
	}

	// Write results in output files
	string output_file=param.files_param.output_path+param.files_param.output_file1;
	Results res(output_file,aver_exchange);
}*/

void ComputationSumFMExchange(map<int,Domain> domain_map,SubNetworkMap network_map,map<int,EPMSystem> epm_map,double cond_mat,map<int,double>& flow_num_div,map<int,double>& flow_ddp_div){

	// 1. Variables
	double alpha_ddp;
	double flow_num,flow_ddp;
	// 2. Loop on the different domains
	for (map<int,Domain>::iterator it=domain_map.begin();it!=domain_map.end();it++){
		alpha_ddp=ReturnAlphaBlock(cond_mat,it->second.domain_size_x(),it->second.domain_size_y(),network_map[it->first]);
		ExchangeCoeffBlockScale(epm_map[it->first],epm_map[it->first].potential,alpha_ddp,flow_num,flow_ddp);
		flow_num_div[flow_num_div.size()]=flow_num/cond_mat;
		flow_ddp_div[flow_ddp_div.size()]=flow_ddp/cond_mat;
	}
}

void ConductivityPlotEPMDFN(Parameters param,Domain domain){
	// logarithm discretization of the matrix conductivity
	int N_sigma=11;
	double sigma_min=1e-12,sigma_max=1e-2,current_sigma;
	scale sigma_m_scale(sigma_min,sigma_max,N_sigma,1);
	vector<double> sigma_m_values=sigma_m_scale.scale_vector();
	ublas_matrix matrix_potential;
	double output_fract_surf,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	map<double,double> eq_cond;
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
	cout << "FracturesIntersectionGrid" << endl;
	FracturesIntersectionGrid(param.simu_param.EPM_param.Nx,param.simu_param.EPM_param.Ny,net_mesh);
	double sigma_f=net_mesh.meshes[0].conductivity;
	for (int i=0;i<N_sigma;i++){
		cout << i << "/" << N_sigma << endl;
		current_sigma=sigma_m_values[i];
		param.domain_param.mat_cond=current_sigma;
		// EPM model with fractures
		cout << "epd_model" << endl;
		EPMSystem epd_model(param,domain,net_mesh,"NO_INTERSECTION");
		// Potential computation
		cout << "PotentialComputation" << endl;
		matrix_potential=epd_model.PotentialComputation();
		// Flow computation
		flow=TotalElectricCurrentEPM(param,matrix_potential,epd_model.porous_cond,RIGHT_BORDER);
		//eq_cond[current_sigma/sigma_f]=flow/Lx*Ly/pot_diff;
		eq_cond[current_sigma]=flow/Lx*Ly/pot_diff;
	}
	string output_file=param.files_param.output_path+param.files_param.output_file1;
	Results results(output_file,eq_cond);
}

void PotentialStudy(Parameters param,Domain domain,int nb_div,int nb_seed){

		// 1. Parameters and variables of the study
		int nb_blocks;	// number of blocks for each division
		double cond_mat=param.domain_param.mat_cond;
		int Nx_total=param.simu_param.EPM_param.Nx,Ny_total=param.simu_param.EPM_param.Ny;
		ublas_vector DFN_potential;ublas_matrix matrix_potential_ddp;
		DDPModel ddp_model;
		map<int,Domain> extracted_domains;
		map<int,ublas_matrix> extracted_potential;
		map<int,EPMSystem> extracted_epm_model;
		map<int,double> averaged_potential,map_potential_ddp;
		map<int,double> error_div;
		for (int num_div=2;num_div<=nb_div;num_div++){
			nb_blocks=pow(2.,num_div-1);
			error_div[nb_blocks]=0;
		}

		// 2. Loop on the number of generated domain (stochastic study)
		for (int num_simu=0;num_simu<nb_seed;num_simu++){

			cout << "num_simu=" << num_simu << endl;

			// 2.1 Network generation
			// Update the seed for generation
			param.simu_param.DFN_param.seed=param.simu_param.DFN_param.seed+num_simu;
			// Define the fracture network
			NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
			FracturesIntersectionGrid(Nx_total,Ny_total,net_mesh);

			// 2.2. Computation of the reference potential
			EPMSystem epmdfn_model=EPMSystem(param,domain,net_mesh);
			epmdfn_model.PotentialComputation();

			// 2.3. Loop on the number of division for the ddp model
			for (int num_div=2;num_div<=nb_div;num_div++){

				cout << "num_div=" << num_div << endl;

				// 2.3.1. Computation of the potential with ddp simulation
				nb_blocks=pow(2.,num_div-1);
				param.simu_param.DDP_param.Nx=nb_blocks;
				param.simu_param.DDP_param.Ny=nb_blocks;
				pair<int,int> final_elec_cells;
				ddp_model=DDPModel(param,domain,net_mesh,final_elec_cells);
				ddp_model.ComputePotential(DFN_potential,matrix_potential_ddp);

				// 2.3.2. Extraction of the reference solution at the block scale
				extracted_domains=DefineSubDomains(domain,nb_blocks,nb_blocks);
				extracted_epm_model=epmdfn_model.DefineSubEPM(extracted_domains,cond_mat);
				averaged_potential=AveragedMatrices(extracted_epm_model);

				// 2.2.3.2. Error computation
				map_potential_ddp=MatrixToMap(matrix_potential_ddp,nb_blocks);
				//error_div[nb_blocks]+=RelativeErrorMap(map_potential_ddp,averaged_potential)/nb_seed;
				error_div[nb_blocks]+=ErrorMapL2(map_potential_ddp,averaged_potential)/nb_seed;
			}
		}

		// Write results in output files
		string output_file=param.files_param.output_path+param.files_param.output_file1,output_file1=param.files_param.output_path+param.files_param.output_file1;
		Results res(output_file,error_div);
}



