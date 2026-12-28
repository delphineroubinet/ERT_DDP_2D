/*
 * EPMDefinition.h
 *
 *  Created on: Apr 25, 2013
 *      Author: delphineroubinet
 */

#ifndef EPMDEFINITION_H_
#define EPMDEFINITION_H_

#include "../Utilitaries/Storage/UblasStructures.h"
#include "EPMComputation.h"


// class to evaluate potential in Equivalent Porous Medium
class EPMSystem{
public:
	// matrix and vector of the linear system
	ublas_matrix matrix_syst;
	ublas_vector vector_syst;
	// spatial discretization
	int Nx;
	int Ny;
	double delta_x;
	double delta_y;
	// domain properties
	ublas_matrix porous_cond; // conductivity of the porous domain
	// boundary conditions of the domain
	BoundaryConditionsEPM bc_def_epm;
	SourceTermsEPM source_terms_epm;
	std::vector<std::pair<int,int> > fract_indices;	// indices of the meshes corresponding to a projected fracture
	ublas_matrix potential;
public:
	EPMSystem(){};
	EPMSystem(Parameters,Domain,std::pair<int,int>& pos,bool modif_bc=false,bool option_hydro=false,bool option_matrix_cond_file=false);
	EPMSystem(Parameters,NetworkMeshes);
	EPMSystem(Parameters,Domain,NetworkMeshes,std::string option=INTERSECTION);
	EPMSystem(Parameters,Domain,std::map<std::string,std::map<int,double> >);
	virtual ~EPMSystem(){};
	void DefinitionLinearSystem(int,int,std::string);
	ublas_matrix PotentialComputation();
	void print_bc_def();
	void SourceTermsImplementation();
	std::map<int,EPMSystem> DefineSubEPMFract(std::map<int,Domain>,SubNetworkMap,double,std::string option=INTERSECTION);
	std::map<int,EPMSystem> DefineSubEPM(std::map<int,Domain>,double);
	void EPMConductivityDefinition(double,pointcpp<double> min_domain=pointcpp<double>(0,0),NetworkMeshes net_mesh=NetworkMeshes(),std::string option=INTERSECTION);
};

std::map<int,ublas_matrix> ExtractMatrixMap(ublas_matrix,std::map<int,Domain>,std::map<int,EPMSystem>);
EPMVisu PotentialComputationEPM(Parameters,Domain,std::pair<int,int>&,double,double,bool modif_bc=false,bool option_hydro=false,bool option_matrix_cond_file=false);
EPMVisu PotentialComputationEPMDFN(Parameters,Domain,NetworkMeshes,double,double);
std::map<int,double> AveragedMatrices(std::map<int,EPMSystem>);
SourceTermsEPM ComputeSourceTermFromFlowEPM1(Parameters,ublas_matrix,ublas_matrix,std::map<int,double>,std::map<int,double>);
SourceTermsEPM ComputeSourceTermFromFlowEPM2(Parameters,SubNetworkMap,ublas_matrix,ublas_matrix,std::map<int,double>,std::map<int,double>);
double ReturnQeff(double);
double ReturnConductivity(double);

ublas_matrix TopographyData(Parameters);


#endif /* EPMDEFINITION_H_ */
