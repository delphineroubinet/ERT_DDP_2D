//============================================================================
// Name        : PERFORM.cpp
// Author      : 
// Version     :
// Copyright   : Your copyright notice
// Description : C++ code for solute transport in heterogeneous fractured porous media
//============================================================================

#include "InputOutput/Parameters.h"
#include "DomainDefinition/Domain.h"
#include "DFNModel/NetworkMeshes.h"
#include "InputOutput/Results.h"
#include "Utilitaries/Storage/Structures.h"
#include "DFNModel/DFNComputation.h"
#include "DFNModel/DFNGeneration.h"
#include "Utilitaries/Visualization/VisuStructures.h"
#include "Utilitaries/Visualization/DisplayResults.h"
#include "EPMModel/EPMDefinition.h"
#include "EllipseComputation/EllipseComputation.h"
#include "DDPModel/DDPModel.h"
#include "DDPModel/DDPStudies.h"
#include "Utilitaries/Math/Operations.h"
#include "DDPModel/ExchangeFunctions.h"
#include "DDPModel/DDPDFNFunctions.h"
#include "ERTExperiments/ERTExperiments.h"

#include <iostream>
#include<sys/stat.h>
#include<sys/types.h>

using namespace std;

int main(int argc, char **argv) {

	clock_t t_begin=clock();
	cout << "PERFORM begin" << endl;

	// 1. Parameter and domain definition reading
	// 1.1. Parameter reading
	Parameters param;
	// 1.2. Domain definition
	Domain domain(param.domain_param.Lx,param.domain_param.Ly);
	// 1.3. Display parameters
	double min_visu=-1,max_visu=-1;

	// 2. Simulation
	// 2.1. DFN generation
	if (param.simu_param.simu_option==DFN_GENERATION){
		bool velocity=true;
		cout << "DFNGeneration" << endl;
		DFNVisu fracture_network=DFNGenerationVisu(param,domain);
		if (velocity){
			double velocity_threshold=1e-10;
			param.simu_param.bc_map_hydro[LEFT_BORDER]=BoundaryConditions(DIRICHLET,1);
			param.simu_param.bc_map_hydro[RIGHT_BORDER]=BoundaryConditions(DIRICHLET,0);
			param.simu_param.bc_map_hydro[TOP_BORDER]=BoundaryConditions(NEUMANN,0);
			param.simu_param.bc_map_hydro[BOTTOM_BORDER]=BoundaryConditions(NEUMANN,0);
			fracture_network.net_mesh=fracture_network.net_mesh.return_backbone(param,velocity_threshold);
		}
		Results results(param.files_param.output_path+param.files_param.output_file1,fracture_network.net_mesh);
	}

	else if (param.simu_param.simu_option==DFN_CTRW){
		cout << "DFN_CTRW" << endl;
		DFNVisu fracture_network=DFNGenerationVisu(param,domain);
		bool velocity=true;
		if (velocity){
			double velocity_threshold=1e-10;
			param.simu_param.bc_map_hydro[LEFT_BORDER]=BoundaryConditions(DIRICHLET,1);
			param.simu_param.bc_map_hydro[RIGHT_BORDER]=BoundaryConditions(DIRICHLET,0);
			param.simu_param.bc_map_hydro[TOP_BORDER]=BoundaryConditions(NEUMANN,0);
			param.simu_param.bc_map_hydro[BOTTOM_BORDER]=BoundaryConditions(NEUMANN,0);
			fracture_network.net_mesh=fracture_network.net_mesh.return_backbone(param,velocity_threshold);
		}
		map<int,double> values_length=fracture_network.net_mesh.ReturnFractureLength();
		map<int,double> values_velocity=fracture_network.net_mesh.ReturnFractureVelocity();
		Results results(param.files_param.output_path+param.files_param.output_file1,fracture_network.net_mesh);
		results.post_processing(param.files_param.output_path+param.files_param.output_file1,values_length);
		results.post_processing(param.files_param.output_path+param.files_param.output_file2,values_velocity);
		DisplayResults(argc,argv,fracture_network);
	}

	// 2.2.0. ERT experiments (Saint Ferron study or other)
	else if (param.simu_param.simu_option==ERT_EXPERIMENT){

		bool option_matrix_cond_file_st_ferron=false;
		if (!option_matrix_cond_file_st_ferron){cout << "option_matrix_cond_file = false" << endl;}

		map<int,pair<int,int> > final_electrodes_list;	// list of electrodes with their number and their cell position in this model
		pair<int,int> final_elec_cells;
		// Verify the source term parameters
		if (param.simu_param.source_terms.size()!=0){cout << "WARNING IN PERFORM.cpp: source term should not be defined in the bc file" << endl;exit(0);}
		param.simu_param.source_terms.push_back(SourceTerm(0.0,0.0,0.0));
		// Read the electrode position
		map<int,pair<double,double> > list_electrode_position=ReadElectrodesPosition(param,option_matrix_cond_file_st_ferron);
		string file_name_init=param.files_param.output_path,file_name;Results results;

		// Loop on the experiments
		if (param.simu_param.model_option==EPM){
			ublas_matrix EPM_potential;BoundaryConditionsEPM bc_def_epm;
			int Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
			BoundaryConditionsDef bc_map=param.simu_param.bc_map;
			bool modif_bc=true,option_hydro=false;
			cout << "Domain definition" << endl;
			EPMSystem epd_model(param,domain,final_elec_cells,modif_bc,option_hydro,option_matrix_cond_file_st_ferron);
			for (map<int,pair<double,double> >::iterator it=list_electrode_position.begin();it!=list_electrode_position.end();it++){
				cout << "Experiment " << it->first << endl;
				EPMSystem epd_model_exp=epd_model;
				// Modify the source term condition
				SourceTermsEPM source_terms_epm_;
				param.simu_param.source_terms[0]=SourceTerm(it->second.first,it->second.second,1);
				if (option_matrix_cond_file_st_ferron){bc_def_epm=BoundaryConditionsDefinitionTestCond(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_,epd_model_exp.porous_cond);}
				else{bc_def_epm=BoundaryConditionsDefinition(domain,Nx,Ny,bc_map,param.simu_param.source_terms,source_terms_epm_);}
				epd_model_exp.source_terms_epm=source_terms_epm_;
				epd_model_exp.SourceTermsImplementation();
				final_elec_cells=epd_model_exp.source_terms_epm.begin()->first;
				// Run each experiment
				EPM_potential=epd_model_exp.PotentialComputation();
				final_electrodes_list[it->first]=final_elec_cells;
				// Write the results
				ostringstream Convert; Convert << it->first;
				file_name=file_name_init;file_name+="Results";file_name+=Convert.str();file_name+=".txt";
				results=Results(file_name,EPM_potential);
			}
		}
		else if (param.simu_param.model_option==DDP){
			bool option_SP=false,option_hydro=false,option_BC=true;
			EPMDFNVisu EPMDFN_Potential;
			// DFN and DDP definition
			cout << "Domain definition" << endl;
			NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
			ublas_vector DFN_potential,potential_all;ublas_matrix matrix_potential;
			DDPModel ddp_model_init(param,domain,net_mesh),ddp_current;
			SourceTermsEPM source_terms_epm_;
			ddp_model_init.bc_def_epm=BoundaryConditionsDefinition(domain,ddp_model_init.Nx,ddp_model_init.Ny,param.simu_param.bc_map,param.simu_param.source_terms,source_terms_epm_);
			ddp_model_init.source_terms_epm=source_terms_epm_;
			// Steady-state simulation
			ddp_model_init.DefineLinearSystem(DFN_potential,matrix_potential,option_SP,option_hydro,option_BC);
			for (map<int,pair<double,double> >::iterator it=list_electrode_position.begin();it!=list_electrode_position.end();it++){
				cout << "Experiment " << it->first << endl;
				ddp_current=ddp_model_init;
				// Modify the source term condition
				param.simu_param.source_terms[0]=SourceTerm(it->second.first,it->second.second,1);
				SourceTermsEPM source_terms_epm_;
				ddp_current.bc_def_epm=BoundaryConditionsDefinition(domain,ddp_current.Nx,ddp_current.Ny,param.simu_param.bc_map,param.simu_param.source_terms,source_terms_epm_);
				ddp_current.source_terms_epm=source_terms_epm_;
				// Source term implementation/update
				for (SourceTermsEPM::iterator it1=source_terms_epm_.begin();it1!=source_terms_epm_.end();it1++){
					ddp_current.vector_syst(return_index(it1->first.first,it1->first.second,ddp_current.Ny)+ddp_current.nb_nodes_fract)+=it1->second;
				}
				// Computation - Linear system solving
				ublas_vector potential=LinearSystemSolving(ddp_current.matrix_syst,ddp_current.vector_syst);
				ddp_current.PotentialFractureMatrixDistribution(potential,DFN_potential,matrix_potential,option_hydro);
				final_electrodes_list[it->first]=ddp_current.source_terms_epm.begin()->first;
				// Write the results
				ostringstream Convert; Convert << it->first;
				file_name=file_name_init;file_name+="Results";file_name+=Convert.str();file_name+=".txt";
				results=Results(file_name,matrix_potential);
			}
		}
		file_name_init+="ElectrodePositionsVF.txt";
		std::ofstream output(file_name_init.c_str(), std::ofstream::out);
		for (map<int,pair<int,int> >::iterator it=final_electrodes_list.begin();it!=final_electrodes_list.end();it++){
			output << it->first << " " << it->second.first << " " << it->second.second << endl;
		}
		output.close();
	}

	else if (param.simu_param.simu_option==ERT_EXPERIMENT_TEST1){
		bool option_matrix_cond_file=false;

		if (param.simu_param.model_option==EPM){
			// Loop on the experiments
			EPMVisu EPM_Potential;
			string file_name_init=param.files_param.output_path,file_name;Results results;
			// Run each experiment
			pair<int,int> final_elec_cells;
			EPM_Potential=ERT_Experiments(param,domain,option_matrix_cond_file,final_elec_cells);
			// Write the results
			file_name=file_name_init;file_name+="Results.txt";
			results=Results(file_name,EPM_Potential.EPM_potential);
			DisplayResults(argc,argv,EPM_Potential);
		}
		else if(param.simu_param.model_option==DDP){
			// Loop on the experiments
			EPMDFNVisu EPMDFN_Potential;bool option_SP=false,option_hydro=false,option_BC=true;
			string file_name_init=param.files_param.output_path,file_name;Results results;
			// Run each experiment
			pair<int,int> final_elec_cells;
			EPMDFN_Potential=PotentialComputationDDP(param,domain,min_visu,max_visu,option_SP,option_hydro,option_BC,final_elec_cells);
			// Write the results
			file_name=file_name_init;file_name+="Results.txt";
			results=Results(file_name,EPMDFN_Potential.EPM_potential);
			DisplayResults(argc,argv,EPMDFN_Potential,"Matrix");
		}
	}

	// 2.2. Potential computation and visualization
	else if (param.simu_param.simu_option==POTENTIAL_COMPUTATION){
		// Discrete Fracture Network representation
		if (param.simu_param.model_option==DFN){
			DFNVisu fracture_network=PotentialComputationDFN(param,domain);
			DisplayResults(argc,argv,fracture_network);
		}
		// Equivalent Porous Media
		else if (param.simu_param.model_option==EPM){
			pair<int,int> final_elec_cells;
			EPMVisu EPM_Potential=PotentialComputationEPM(param,domain,final_elec_cells,min_visu,max_visu);

			ublas_matrix potential_matrix=EPM_Potential.EPM_potential;
			ublas_vector potential_vector(param.simu_param.EPM_param.Nx);
			int middle_i=(param.simu_param.EPM_param.Nx-1)*0.5;
			for (int j=0;j<param.simu_param.EPM_param.Ny;j++){
				potential_vector(param.simu_param.EPM_param.Ny-1-j)=potential_matrix(middle_i,j);
			}
			Results results(param.files_param.output_path+param.files_param.output_file1,potential_vector);

			//Results results(param.files_param.output_path+param.files_param.output_file,EPM_Potential.EPM_potential);
			DisplayResults(argc,argv,EPM_Potential);
		}
		// Equivalent Porous Media with a projected DFN
		else if (param.simu_param.model_option==EPMDFN){
			NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
			EPMVisu EPM_Potential=PotentialComputationEPMDFN(param,domain,net_mesh,min_visu,max_visu);
			DisplayResults(argc,argv,EPM_Potential);
		}
		// Discrete Dual Porosity representation
		else if (param.simu_param.model_option==DDP){
			EPMDFNVisu EPMDFN_Potential=PotentialComputationDDP(param,domain,min_visu,max_visu);
			DisplayResults(argc,argv,EPMDFN_Potential,"Matrix");	// "Matrix/Current" to display electric potential or current
		}
		else{cout << "WARNING in main (PERFORM.cpp): solving method not implemented" << endl;}
	}

	// 2.3. Permeability ellipse computation for DFN domain
	else if (param.simu_param.simu_option==PERMEABILITY_ELLIPSE){
		EllipseComputation(param,domain,param.simu_param.model_option,param.files_param.output_path+param.files_param.output_file1);
	}

	else if (param.simu_param.simu_option==CONDUCTIVITY_PLOT){
		if (param.simu_param.model_option==DDP){
			ConductivityPlotDDP(param,domain);
		}
		else if (param.simu_param.model_option==EPMDFN){
			ConductivityPlotEPMDFN(param,domain);
		}
	}

	else if (param.simu_param.simu_option==ARCHIE_DDP_PARALLEL){
		if (param.simu_param.model_option==DDP){ArchieDDP1(param,domain);}
	}
	else if (param.simu_param.simu_option==ARCHIE_DDP_COMPLEX){
		if (param.simu_param.model_option==DDP){
			//ArchieDDP2(param,domain);
			DFNVisu fracture_network;
			ArchieDDP3(param,domain,fracture_network);
			fracture_network.option="DFN";
			fracture_network.Lx=domain.domain_size_x();
			fracture_network.Ly=domain.domain_size_y();
			DisplayResults(argc,argv,fracture_network);
		}
		else if (param.simu_param.model_option==DFN){ArchieDFN(param,domain);}
	}


	// 2.4. Study of the flow exchanged between fractures and matrix at the matrix-block scale
	/*else if (param.simu_param.simu_option==EXCHANGE_STUDY){
		if (param.simu_param.model_option==EPMDFN){
			int nb_div=3,nb_seed=1; // nb_div:number of times that we divide the domain and nb_seed:number of generated domain
			ExchangeStudy(param,domain,nb_div,nb_seed);
		}
		else if (param.simu_param.model_option==DDP){
			ExchangeStudy2(param,domain);
		}
	}*/
	// 2.5. Comparison of the potential with DDP and EPMDFN
	else if (param.simu_param.simu_option==POTENTIAL_STUDY){
		int nb_div=param.simu_param.DDP_param.nb_div,nb_seed=param.simu_param.DDP_param.nb_seed;
		PotentialStudy(param,domain,nb_div,nb_seed);
	}
	else if (param.simu_param.simu_option=="TEST"){
		cout << "TEST" << endl;
		int size1=1e5,size2=size1;
		ublas_matrix matrix_syst(size1,size2);
		//print_matrix(matrix_syst);
	}
	else if (param.simu_param.simu_option==ELECTRICAL_CURRENT){
		if (param.simu_param.model_option==DDP){
			FlowComputationDDP(param,domain);
		}
	}

	// SP0: test section - not validated
	else if (param.simu_param.simu_option==SP0){
		cout << "Option SP0: test for SP simulations" << endl;
		// DFN Generation
		NetworkMeshes fracture_network;
		if (param.simu_param.model_option==DFN||param.simu_param.model_option==DDP){
			fracture_network=DFNGeneration(param,domain);
		}
		// Modif DFN
		bool modif=true;
		if (modif){DFNModif1(fracture_network);}

		 if (param.simu_param.model_option==DDP){
			 SubNetworkMap sunetworks=DDPNetworkMeshes(fracture_network,param.simu_param.DDP_param.Nx,param.simu_param.DDP_param.Ny);
		 }
		SourceTermDFN source_term_DFN;
		if (param.simu_param.model_option==DFN||param.simu_param.model_option==DDP){
			// Flow velocity computation and related source term for electric potential computation
			ublas_vector DFN_hydro=ComputeFlowVelocities(fracture_network,param,domain);
			fracture_network.print_velocities1();
			source_term_DFN=fracture_network.ComputeSourceTermFromFlow(param.simu_param.model_option,param.files_param.input_path);
			Results res1(param.files_param.output_path+param.files_param.output_file1,fracture_network,DFN_hydro);
		}
		// Electrical potential
		if (param.simu_param.model_option==DFN){
			BoundaryConditionsDFN bc_map_dfn=ReturnBoundCondDFN(domain,param.simu_param.bc_map,fracture_network.border_map,fracture_network.nodes_map);
			ublas_vector DFN_potential=DFNComputationClassic(fracture_network,bc_map_dfn,source_term_DFN,"conductivity");
			Results res1(param.files_param.output_path+param.files_param.output_file2,fracture_network,DFN_potential);
		}
		else if (param.simu_param.model_option==DDP){
			ublas_vector DFN_potential;ublas_matrix matrix_potential;
			DDPModel ddp_model(param,domain,fracture_network);
			pair<double,double> top_corner=make_pair<double,double>(ddp_model.Nx-1,ddp_model.Ny-1);
			map<std::string,BoundaryConditions> bc_map_top_corner=ddp_model.bc_def_epm[top_corner];
			bc_map_top_corner[TOP_BORDER]=BoundaryConditions(DIRICHLET,0);
			ddp_model.bc_def_epm[top_corner]=bc_map_top_corner;
			ddp_model.source_terms_dfn=source_term_DFN;
			ddp_model.ComputePotential(DFN_potential,matrix_potential);
			Results res1(param.files_param.output_path+param.files_param.output_file2,fracture_network,DFN_potential);
			Results res2(param.files_param.output_path+param.files_param.output_file3,matrix_potential);
		}
		else if (param.simu_param.model_option==EPM){
			/*EPMSystem epd_model(param,domain);
			ublas_matrix potential=epd_model.PotentialComputation();
			Results results(param.files_param.output_path+param.files_param.output_file3,potential);*/
			cout << "WARNING in main (PERFORM.cpp): option commented" << endl;
		}
	}

	// SP1: combination of SP, ERT and ellipse representation with fluid flow only in the fractures - validated
	else if (param.simu_param.simu_option==SP1&&param.simu_param.model_option==DDP){
		cout << "Option SP1: fluid flow in the fractures and SP-electric current in both fractures and matrix" << endl;
		// 1. DFN Generation and subnetwork definition (for DDP)
		bool modif=false,option_SP=true;
		cout << "Fracture network generation" << endl;
		NetworkMeshes fracture_network(domain,param,param.simu_param.simu_option);
		if (modif){DFNModif1(fracture_network);}
		SubNetworkMap sunetworks=DDPNetworkMeshes(fracture_network,param.simu_param.DDP_param.Nx,param.simu_param.DDP_param.Ny);

		// 2. SP simulations
		cout << "Flow computation" << endl;
		// 2.1. Flow computation
		SourceTermDFN source_term_DFN;
		// Flow velocity computation and related source term for electric potential computation
		ublas_vector DFN_hydro=ComputeFlowVelocities(fracture_network,param,domain,option_SP);

		// 2.2. Electrical potential
		cout << "SP simulations" << endl;
		// Models definition
		ublas_vector DFN_potential;ublas_matrix matrix_potential;
		DDPModel ddp_model1(param,domain,fracture_network);
		ddp_model1.bc_map=ReturnBCMapSPDFN(fracture_network,param.simu_param.bc_map);

		// Charge excess considered in the DDP model
		source_term_DFN=fracture_network.ComputeSourceTermFromFlow(param.simu_param.model_option,param.files_param.input_path);
		ddp_model1.source_terms_dfn=source_term_DFN;
		// Electrical potential computation
		bool option_hydro=false,option_SP_BC=true;option_SP=false; // SP taken into account with source terms in the DFN - not in the DDP model
		ddp_model1.ComputePotential(DFN_potential,matrix_potential,option_SP,option_hydro,option_SP_BC);

		// Result output
		cout << "Writing results" << endl;
		Results res1(param.files_param.output_path+param.files_param.output_file1,fracture_network,DFN_hydro);
		Results res2(param.files_param.output_path+param.files_param.output_file2,fracture_network,DFN_potential);
		Results res3(param.files_param.output_path+param.files_param.output_file4,matrix_potential);
		/*Results res5(param.files_param.output_path+param.files_param.output_file5,ddp_model1.subnetwork_map,DFN_hydro,ddp_model1.delta_x,ddp_model1.Ny);
		Results res6(param.files_param.output_path+param.files_param.output_file6,ddp_model1.subnetwork_map,DFN_potential,ddp_model1.delta_x,ddp_model1.Ny);*/

		// 3. ERT simulations
		bool ERT=false;
		Parameters param2=param;
		if (ERT){
			cout << "ERT simulations" << endl;
			// Modification of the boundary conditions
			BoundaryConditionsDef bc_map_classic=DefineBoundaryConditions(CONFIG3);
			param2.simu_param.bc_map=bc_map_classic;
			// Model definition
			DDPModel ddp_model2(param2,domain,fracture_network);
			// Potential computation
			ddp_model2.ComputePotential(DFN_potential,matrix_potential);
			// Result output
			Results res3(param.files_param.output_path+param.files_param.output_file3,fracture_network,DFN_potential);
			Results res4(param.files_param.output_path+param.files_param.output_file4,matrix_potential);
		}

		// 4. Equivalent conductivity ellipse computation
		bool ellipse=false;
		if (ellipse){
			cout << "ERT ellipse computation" << endl;
			string output_file=param.files_param.output_path+param.files_param.output_file5;
			EllipseComputation(param2,domain,param.simu_param.model_option,output_file);
		}
	}

	// SP2: fluid flow and electric current in both fractures and matrix - validated
	else if (param.simu_param.simu_option==SP2){
		cout << "Option SP2: fluid flow and SP-electric current in both fractures and matrix" << endl;
		if (param.simu_param.model_option!=DDP){cout << "WARNING in PERFORM.cpp: option not implemented" << endl;}
		bool modif=false;
		// 1. DFN Generation
		cout << "Fracture network generation" << endl;
		NetworkMeshes fracture_network=DFNGeneration(param,domain);
		// Modif DFN
		if (modif){DFNModif1(fracture_network);}
		SubNetworkMap sunetworks=DDPNetworkMeshes(fracture_network,param.simu_param.DDP_param.Nx,param.simu_param.DDP_param.Ny);
		// 2. Flow velocity computation
		cout << "SP simulations" << endl;
		ComputeHydroPotentialSP(param,domain,fracture_network);
		// 3. ERT simulations
		bool ERT=false;
		Parameters param2=param;
		if (ERT){
			cout << "ERT simulations" << endl;
			// Modification of the boundary conditions
			BoundaryConditionsDef bc_map_classic=DefineBoundaryConditions(CONFIG3);
			param2.simu_param.bc_map=bc_map_classic;
			// Model definition
			DDPModel ddp_model2(param2,domain,fracture_network);
			// Potential computation
			ublas_vector DFN_potential;ublas_matrix matrix_potential;
			ddp_model2.ComputePotential(DFN_potential,matrix_potential);
			// Result output
			Results res5(param.files_param.output_path+param.files_param.output_file5,fracture_network,DFN_potential);
			Results res6(param.files_param.output_path+param.files_param.output_file6,matrix_potential);
		}

		// 4. Equivalent conductivity ellipse computation
		bool ellipse=false;
		if (ellipse){
			cout << "ERT ellipse computation" << endl;
			string output_file=param.files_param.output_path+param.files_param.output_file7;
			EllipseComputation(param2,domain,param.simu_param.model_option,output_file);
		}

	}

	else{cout << "WARNING in main (PERFORM.cpp): simulation option not implemented" << endl;}

	cout << "PERFORM end" << endl;
	cout << "CPU Time = " << (clock()-t_begin)/CLOCKS_PER_SEC << endl;

	return 0;
}
