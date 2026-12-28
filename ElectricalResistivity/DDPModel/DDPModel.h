/*
 * DDPModel.h
 *
 *  Created on: Apr 29, 2013
 *      Author: delphineroubinet
 */

#ifndef DDPMODEL_H_
#define DDPMODEL_H_

#include "../Utilitaries/Storage/UblasStructures.h"
#include "../DFNModel/DFNComputation.h"
#include "../InputOutput/BoundaryConditions.h"
#include "../EPMModel/EPMDefinition.h"


class DDPModel{
public:
	// Porous domain definition
	int Nx;	// number of cells (or blocks) discretizing the porous domain
	int Ny;
	double delta_x;	// size of the cells (or blocks) discretizing the porous domain
	double delta_y;
	ublas_matrix porous_cond_elec;	// electrical conductivity of the porous domain
	ublas_matrix porous_cond_hydro;	// hydraulic conductivity of the porous domain
	ublas_matrix porous_perm;	// permeability of the porous domain
	ublas_matrix porous_cond;	// current conductivity of the porous domain
	BoundaryConditionsEPM bc_def_epm;	// boundary conditions for the porous domain
	SourceTermsEPM source_terms_epm;
	// DFN domain definition
	SubNetworkMap subnetwork_map;	// division of the fracture network in subnetwork at the block-scale
	BoundaryConditionsDFN bc_map;	// boundary conditions definition for the fracture network
	SourceTermDFN source_terms_dfn;
	int nb_nodes_fract;
	// Definition for the fracture-matrix interaction
	ublas_matrix AlphaBlock;
	ublas_matrix AlphaBlockHydro;
	// Linear system definition
	ublas_matrix matrix_syst;	// matrix of the linear system
	ublas_vector vector_syst;	//  second member of the linear system
	ublas_vector vector_hydro_head;	//  vector of hydraulic heads
	ublas_matrix matrix_hydro_head;	//  matrix of hydraulic heads
public:
	DDPModel(){};
	DDPModel(Parameters,Domain,NetworkMeshes,std::pair<int,int>&,bool option_hydro=false);
	DDPModel(Parameters,Domain,NetworkMeshes,bool option_hydro=false);
	DDPModel(Parameters,Domain,NetworkMeshes,std::map<std::string,std::map<int,double> >);
	virtual ~DDPModel(){};
	void ComputePotential(ublas_vector&,ublas_matrix&,bool option_SP=false,bool option_hydro=false,bool option_SP_BC=false);
	void DefineLinearSystem(ublas_vector&,ublas_matrix&,bool option_SP=false,bool option_hydro=false,bool option_SP_BC=false);
	void DFNDDPLinearSystem(std::vector<FractureMesh>,int,double,double alpha_block_hydro=0,bool option_SP=false,bool option_hydro=false);
	void DefinitionLinearSystem(int,std::pair<int,int>,std::string);
	void PorousDDPLinearSystem(std::vector<FractureMesh>,int,double,double alpha_block_hydro=0,bool option_SP=false,bool option_hydro=false);
	void BCDDPLinearSystem();
	void PotentialFractureMatrixDistribution(ublas_vector,ublas_vector&,ublas_matrix&,bool option_hydro=false);
	ublas_matrix FMExchangeComputation(ublas_vector,ublas_matrix);
	void EvaluateFlowVelocitiesDDPDFN(ublas_vector,ublas_matrix);
};

void print_subnetwork(SubNetworkMap);

void ComputeSourceTermFromFlowDDP(Parameters,DDPModel,NetworkMeshes,ublas_matrix,ublas_matrix,std::map<int,double>,std::map<int,double>,SourceTermDFN &,SourceTermsEPM &);
void ComputeHydroPotentialSP(Parameters,Domain,NetworkMeshes);

BoundaryConditionsDFN ReturnBCMapSPDFN(NetworkMeshes,BoundaryConditionsDef);


#endif /* DDPMODEL_H_ */
