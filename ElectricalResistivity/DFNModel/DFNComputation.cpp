/*
 * DFNComputation.cpp
 *
 *  Created on: Apr 22, 2013
 *      Author: delphineroubinet
 */

#include "DFNComputation.h"


using namespace std;

DFNVisu PotentialComputationDFN(Parameters param,Domain domain){
	// DFN definition
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);
	// Definition of DFN boundary conditions
	BoundaryConditionsDFN bc_map_dfn=ReturnBoundCondDFN(domain,param.simu_param.bc_map,net_mesh.border_map,net_mesh.nodes_map);
	// Potential computation
	ublas_vector DFN_potential=DFNComputationClassic(net_mesh,bc_map_dfn);

	double output_fract_surf;
	double flow=TotalElectricCurrentDFN(param,net_mesh,DFN_potential,bc_map_dfn,output_fract_surf);

	// Potential visualization
	return DFNVisu(param.domain_param.Lx,param.domain_param.Ly,net_mesh,DFN_potential,"POTENTIAL_CLASSIC");
}

double PotentialComputationDFNFlow(Parameters param,Domain domain,NetworkMeshes net_mesh){
	// Definition of DFN boundary conditions
	BoundaryConditionsDFN bc_map_dfn=ReturnBoundCondDFN(domain,param.simu_param.bc_map,net_mesh.border_map,net_mesh.nodes_map);
	// Potential computation
	ublas_vector DFN_potential=DFNComputationClassic(net_mesh,bc_map_dfn);

	double output_fract_surf;
	return TotalElectricCurrentDFN(param,net_mesh,DFN_potential,bc_map_dfn,output_fract_surf);
}

BoundaryConditionsDFN ReturnBoundCondDFN(Domain domain,BoundaryConditionsDef bc_map_classic,BordersMap border_map,NodesMap nodes_map){
	// 1. Variables
	BoundaryConditionsDFN bc_map;int index;string bc_type,border1,border2;double position,border_dist,bc_value;
	// 2. Loop on each node of the fracture network
	for (map<int,string>::iterator it=border_map.begin();it!=border_map.end();it++){
		index=it->first;bc_type=bc_map_classic[it->second].bc_type;
		// 2.1. Classical affectation (boundary condition value is known)
		if (bc_type==DIRICHLET||bc_type==NEUMANN){
			bc_map[index]=bc_map_classic[it->second];
		}
		// 2.2. Specific affectation (boundary condition value has to be defined)
		else if (bc_type==DIR_GRADIENT){
			// Position of the node on the border
			position=domain.ReturnBorderCoordinate(nodes_map[index],border_dist,border1,border2);
			// Boundary condition value at this position
			if (bc_map_classic[border1].bc_type!=DIRICHLET||bc_map_classic[border2].bc_type!=DIRICHLET){
				cout << "WARNING in ReturnBoundCondDFN (DFNComputation.cpp): case not implemented" << endl;
			}
			else{
				bc_value=(bc_map_classic[border2].bc_value-bc_map_classic[border1].bc_value)/border_dist*position+bc_map_classic[border1].bc_value;
				bc_map[index]=BoundaryConditions(DIRICHLET,bc_value);
			}
		}
		else if (bc_type==MIXED_BC){cout << "WARNING in ReturnBoundCondDFN (DFNComputation.cpp): boundary condition type not implemented" << endl;}
		else{cout << "WARNING in ReturnBoundCondDFN (DFNComputation.cpp): boundary condition type not implemented" << endl;}
	}
	return bc_map;
}

ublas_vector DFNComputationClassic(NetworkMeshes net_mesh,BoundaryConditionsDFN bc_map){
	SourceTermDFN source_term_DFN;
	return DFNComputationClassic(net_mesh,bc_map,source_term_DFN);
}
/*ublas_vector DFNComputationClassic(NetworkMeshes net_mesh,BoundaryConditionsDFN bc_map,SourceTermDFN source_term_DFN){
	ublas_vector DFN_potential=InitializationVector(net_mesh.cpt_inter);
	return DFNComputationClassic(net_mesh,bc_map,source_term_DFN,DFN_potential);
}*/

ublas_vector DFNComputationClassic(NetworkMeshes net_mesh,BoundaryConditionsDFN bc_map,SourceTermDFN source_term_DFN,string option,set<int> connected_nodes){
		//ublas_vector DFN_potential){
	// 1. Nodes definition
	NodeFracturesMap node_fract_map=net_mesh.ReturnNodeFracturesMap();
	int nb_nodes=node_fract_map.size();

	// 2. Linear system definition
	ublas_matrix mat_syst(nb_nodes,nb_nodes); ublas_vector vect_syst(nb_nodes);

	// 2.1. Loop on each node
	double value;
	if (option=="conductivity"){
		for (NodeFracturesMap::iterator it1=node_fract_map.begin();it1!=node_fract_map.end();it1++){
			// Matrix affectation - Loop on corresponding fractures
			for (ElecPropMap::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
				value=it2->second.aperture*it2->second.conductivity/it2->second.length;
				mat_syst(it1->first,it2->first)-=value;
				mat_syst(it1->first,it1->first)+=value;
			}
			// Vector affectation
			vect_syst(it1->first)=0;
		}
	}
	else if (option=="velocity"){
		for (NodeFracturesMap::iterator it1=node_fract_map.begin();it1!=node_fract_map.end();it1++){
			// Matrix affectation - Loop on corresponding fractures
			for (ElecPropMap::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
				value=it2->second.ReturnTransmissivity()/it2->second.length;
				mat_syst(it1->first,it2->first)-=value;
				mat_syst(it1->first,it1->first)+=value;
			}
			// Vector affectation
			vect_syst(it1->first)=0;
		}
	}
	else {cout << "WARNING in DFNComputationClassic (DFNComputation.cpp): option not defined" << endl;}

	// 3. Source term affectation
	for (SourceTermDFN::iterator it=source_term_DFN.begin();it!=source_term_DFN.end();it++){
		vect_syst(it->first)+=it->second;
	}

	// 4. Boundary conditions affectation
	ElecPropMap elec_prop;
	for (BoundaryConditionsDFN::iterator it1=bc_map.begin();it1!=bc_map.end();it1++){
		// electric potential affectation
		if (it1->second.bc_type==DIRICHLET){
			// cancel previous values
			elec_prop=node_fract_map[it1->first];
			for (ElecPropMap::iterator it2=elec_prop.begin();it2!=elec_prop.end();it2++){mat_syst(it1->first,it2->first)=0;}
			// new value affectation
			mat_syst(it1->first,it1->first)=1;
			vect_syst(it1->first)=it1->second.bc_value;
		}
		// electric current affectation
		else if (it1->second.bc_type==NEUMANN){
			// new value affectation
			vect_syst(it1->first)=it1->second.bc_value;
		}
		else{cout << "WARNING in DFNComputation.cpp: boundary condition not implemented" << endl;}
	}
	// 5. Linear system solution
	return LinearSystemSolving(mat_syst,vect_syst);
}

ublas_vector ComputeFlowVelocities(NetworkMeshes& net_mesh,Parameters param,Domain domain,bool option_SP){

	param.simu_param.bc_map[LEFT_BORDER]=BoundaryConditions(param.simu_param.bc_map_hydro[LEFT_BORDER].bc_type,param.simu_param.bc_map_hydro[LEFT_BORDER].bc_value);
	param.simu_param.bc_map[RIGHT_BORDER]=BoundaryConditions(param.simu_param.bc_map_hydro[RIGHT_BORDER].bc_type,param.simu_param.bc_map_hydro[RIGHT_BORDER].bc_value);
	param.simu_param.bc_map[TOP_BORDER]=BoundaryConditions(param.simu_param.bc_map_hydro[TOP_BORDER].bc_type,param.simu_param.bc_map_hydro[TOP_BORDER].bc_value);
	param.simu_param.bc_map[BOTTOM_BORDER]=BoundaryConditions(param.simu_param.bc_map_hydro[BOTTOM_BORDER].bc_type,param.simu_param.bc_map_hydro[BOTTOM_BORDER].bc_value);
	BoundaryConditionsDFN bc_map_dfn=ReturnBoundCondDFN(domain,param.simu_param.bc_map,net_mesh.border_map,net_mesh.nodes_map);

	// hydraulic head computation
	SourceTermDFN source_term_DFN;
	if (option_SP){
		cout << "MODIFICATION SOURCE TERMS FOR SP SIMULATIONS - injection in the center of the domain set to 0.8*e-3m2/s" << endl;
		int node_index1=net_mesh.ReturnIndex(CgalPoint2D(0.5*domain.domain_size_x(),0.5*domain.domain_size_y()),"warning");
		source_term_DFN[node_index1]=-0.8*1e-3;
	}

	ublas_vector DFN_potential=DFNComputationClassic(net_mesh,bc_map_dfn,source_term_DFN,"velocity");
	// flow velocity computation
	net_mesh.EvaluateFlowVelocities(DFN_potential);
	return DFN_potential;
}

/*
ublas_vector ComputeFlowVelocities(NetworkMeshes& net_mesh,Parameters param,Domain domain){

	// Definition of DFN boundary conditions
	cout << "MODIFICATION OF THE BOUNDARY CONDITIONS FOR THE FLOW COMPUTATION" << endl;
	param.simu_param.bc_map[LEFT_BORDER]=BoundaryConditions(DIRICHLET,0.001);
	param.simu_param.bc_map[RIGHT_BORDER]=BoundaryConditions(DIRICHLET,0.);
	//param.simu_param.bc_map[TOP_BORDER]=BoundaryConditions(NEUMANN,0.);
	//param.simu_param.bc_map[BOTTOM_BORDER]=BoundaryConditions(NEUMANN,0.);
	param.simu_param.bc_map[TOP_BORDER]=BoundaryConditions(DIR_GRADIENT,0.);
	param.simu_param.bc_map[BOTTOM_BORDER]=BoundaryConditions(DIR_GRADIENT,0.);
	BoundaryConditionsDFN bc_map_dfn=ReturnBoundCondDFN(domain,param.simu_param.bc_map,net_mesh.border_map,net_mesh.nodes_map);

	// define backbone
	cout << "return_backbone" << endl;
	set<int> connected_nodes=net_mesh.return_backbone();

	// hydraulic head computation
	cout << "DFNComputationClassic" << endl;
	SourceTermDFN source_term_DFN;
	ublas_vector DFN_potential=DFNComputationClassic(net_mesh,bc_map_dfn,source_term_DFN,"velocity",connected_nodes);

	// flow velocity computation
	cout << "EvaluateFlowVelocities" << endl;
	net_mesh.EvaluateFlowVelocities(DFN_potential);
	return DFN_potential;
}
*/


/*void DFNDDPLinearSystem(SubNetworkMap subnetwork_map,BoundaryConditionsDFN bc_map,double mat_cond,double delta_x,ublas_matrix& mat_syst,ublas_vector& vect_syst){
	// 1. Variables
	double L,a1,a2,a3,coeff;
	int nb_nodes_fract=ReturnNbNodes(subnetwork_map),index1,index2;
	// 2. System definition
	// 2.1. DFN linear system
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
			coeff=it2->aperture*it2->conductivity;
			L=it2->ReturnLength();
			index1=it2->p_ori.index,index2=it2->p_tar.index;
			// fracture value affectation for the node1 (x=0 or phi_i)
			ReturnDerivativeCoeffFull(0,L,it2->conductivity,mat_cond,delta_x,a1,a2,a3);
			mat_syst(index1,index1)+=coeff*a1;
			mat_syst(index1,index2)+=coeff*a2;
			mat_syst(index1,it1->first+nb_nodes_fract)+=coeff*a3;
			// fracture value affectation for the node2 (x=L or phi_(i+1))
			ReturnDerivativeCoeffFull(L,L,it2->conductivity,mat_cond,delta_x,a1,a2,a3);
			mat_syst(index2,index1)-=coeff*a1;
			mat_syst(index2,index2)-=coeff*a2;
			mat_syst(index2,it1->first+nb_nodes_fract)-=coeff*a3;
		}
	}
	// 3. Boundary conditions affectation
	// 3.1. DFN boundary conditions
	for (BoundaryConditionsDFN::iterator it1=bc_map.begin();it1!=bc_map.end();it1++){
		// electric potential affectation
		if (it1->second.bc_type==DIRICHLET){
			// cancel previous values
			for (int i=0;i<mat_syst.size2();i++){mat_syst(it1->first,i)=0;}
			// new value affectation
			mat_syst(it1->first,it1->first)=1;
			vect_syst(it1->first)=it1->second.bc_value;
		}
		// electric current affectation
		else if (it1->second.bc_type==NEUMANN){
			// new value affectation
			vect_syst(it1->first)=it1->second.bc_value;
		}
		else{cout << "WARNING in DFNComputation.cpp: boundary condition not implemented" << endl;}
	}
}*/

ublas_vector DFNComputationRadialDiffusion(NetworkMeshes net_mesh,BoundaryConditionsDFN bc_map,double cond_fract,double conductivity_matrix){
	// 1. Nodes definition
	NodeFracturesMap node_fract_map=net_mesh.ReturnNodeFracturesMap();
	int nb_nodes=node_fract_map.size();
	// 2. Linear system definition
	ublas_matrix mat_syst(nb_nodes,nb_nodes); ublas_vector vect_syst(nb_nodes);
	// 2.1. Loop on each node
	double value1,value2,coeff,length,k;
	for (NodeFracturesMap::iterator it1=node_fract_map.begin();it1!=node_fract_map.end();it1++){
		// Matrix affectation - Loop on corresponding fractures
		for (ElecPropMap::iterator it2=it1->second.begin();it2!=it1->second.end();it2++){
			coeff=it2->second.aperture*it2->second.conductivity;
			length=it2->second.length;
			k=4*conductivity_matrix/(it2->second.aperture*0.5*it2->second.aperture*0.5*it2->second.conductivity);
			value1=coeff*2*sqrt(k)/(1-exp(-2*sqrt(k)*length));
			value2=coeff*2*sqrt(k)*(1+exp(-2*sqrt(k)*length))/(1-exp(-2*sqrt(k)*length));
			mat_syst(it1->first,it2->first)=-value1;
			mat_syst(it1->first,it1->first)+=value2;
		}
		// Vector affectation
		vect_syst(it1->first)=0;
	}
	// 3. Boundary conditions affectation
	for (BoundaryConditionsDFN::iterator it1=bc_map.begin();it1!=bc_map.end();it1++){
		// electric potential affectation
		if (it1->second.bc_type==DIRICHLET){
			// cancel previous values
			for (int i=0;i<mat_syst.size2();i++){mat_syst(it1->first,i)=0;}
			// new value affectation
			mat_syst(it1->first,it1->first)=1;
			vect_syst(it1->first)=it1->second.bc_value;
		}
		// electric current affectation
		else if (it1->second.bc_type==NEUMANN){
			// new value affectation
			vect_syst(it1->first)=it1->second.bc_value;
		}
		else{cout << "WARNING in DFNComputation.cpp: boundary condition not implemented" << endl;}
	}
	// 4. Linear system solution
	return LinearSystemSolving(mat_syst,vect_syst);
}

double AnalyticalSolutionFractureClassic(double x,double x0,double x1,double y0,double y1){
	return (y1-y0)/(x1-x0)*x+(y0*x1-y1*x0)/(x1-x0);
}

double AnalyticalSolutionFractureMatrix(double x,double L,double y0,double y1,double k,double pot_matrix){
	double beta,gammax,gammaL,k_;
	k_=sqrt(k);
	gammax=exp(-k_*x)-exp(k_*x);
	gammaL=exp(-k_*L)-exp(k_*L);
	beta=exp(k_*x)-gammax/gammaL*exp(k_*L);
	return beta*y0+gammax/gammaL*y1+(1-gammax/gammaL-beta)*pot_matrix;
}

double AnalyticalSolutionFractureRadialDiffusion(double x,double x0,double x1,double y0,double y1,double cond_matrix,double aperture,double cond_fract){
	double length=x1-x0;
	double k=4*cond_matrix/(aperture*0.5*aperture*0.5*cond_fract);
	double A=(y0*exp(-sqrt(k)*length)-y1)/(exp(sqrt(k)*(x0-length))-exp(sqrt(k)*x1));
	double B=(y1-y0*exp(sqrt(k)*length))/(exp(-sqrt(k)*x1)-exp(sqrt(k)*(length-x0)));
	return A*exp(sqrt(k)*x)+B*exp(-sqrt(k)*x);
}

double MetricElecFlow(double fract_cond,double pot2,double pot1,double L){
	return -fract_cond*(pot2-pot1)/L;
}

// return the total electric current going out of extremities with a potential enforced to 0
double TotalElectricCurrentDFN(Parameters param,NetworkMeshes net_mesh,ublas_vector potential,BoundaryConditionsDFN bc_map,double& output_fract_surf){
	double total_elec_flow=0;output_fract_surf=0;
	NodeFracturesMap node_fract_map=net_mesh.ReturnNodeFracturesMap();
	for (BoundaryConditionsDFN::iterator it1=bc_map.begin();it1!=bc_map.end();it1++){
		if (it1->second.bc_type==DIRICHLET&&it1->second.bc_value==0){
			for (ElecPropMap::iterator it2=node_fract_map[it1->first].begin();it2!=node_fract_map[it1->first].end();it2++){
				total_elec_flow+=it2->second.aperture*MetricElecFlow(it2->second.conductivity,potential[it1->first],potential[it2->first],it2->second.length);
				output_fract_surf+=it2->second.aperture;
			}
		}
	}
	return total_elec_flow;
}

void ArchieDFN(Parameters param,Domain domain){

	// Variables
	//string option="parallel";
	string option="random";
	bool continue_loop=true;
	ublas_vector potential_dfn;
	double output_fract_surf,flow,Lx=param.domain_param.Lx,Ly=param.domain_param.Ly,pot_diff=1;
	double eq_cond,phif;map<double,double> res;

	// Fracture network properties
	// General properties
	NetworkMeshes net_mesh;net_mesh.domain=domain;BoundaryConditionsDFN bc_map_dfn;
	double cond_fract=10, aperture=1e-3;
	int nb_fract_current=1,nb_fract_max=20;
	// Parallel fractures
	int family_nb=1;FractureFamilyMap fract_family_map;double angle=0;
	double fract_spacing=1e-3;
	// Random fractures
	double a=-1,percolation_param=10,perc_param_max=18,seed=0;

	// Simulations
	while (continue_loop){

		// Fracture network generation
		// Parallel fractures
		if (option=="parallel"){
			FractureFamilyMap fract_family_map;
			for (int i=0;i<family_nb;i++){fract_family_map[i]=FractureFamilyDesc(nb_fract_current,angle,aperture,cond_fract,fract_spacing);}
			net_mesh=DFNGenerationParallel(domain,fract_family_map);
			nb_fract_current++;
			if (nb_fract_current>nb_fract_max){continue_loop=false;}
		}
		// Random fracture
		else if (option=="random"){
			cout << "percolation parameter = " << percolation_param << endl;
			net_mesh=DFNGenerationRandomWithIntersections(domain,a,percolation_param,aperture,cond_fract,seed);
			net_mesh=net_mesh.return_backbone(param,EPSILON);
			while (!net_mesh.connected(param,EPSILON)){
				seed++;
				cout << "Seed = " << seed << endl;
				net_mesh=DFNGenerationRandomWithIntersections(domain,a,percolation_param,aperture,cond_fract,seed);
				net_mesh=net_mesh.return_backbone(param,EPSILON);
			}
			percolation_param=percolation_param+2;
			if (percolation_param>perc_param_max){continue_loop=false;}
		}

		// electric current flow computation
		flow=PotentialComputationDFNFlow(param,domain,net_mesh);
		phif=net_mesh.ReturnPorosity();
		// Results
		eq_cond=flow/Lx*Ly/pot_diff;
		// mf coefficient
		res[phif]=std::log(eq_cond/cond_fract)/std::log(phif);

		cout << phif << endl;
	}

	// Output
	string output_file=param.files_param.output_path+"simu7.txt";
	Results results(output_file,res);
}

