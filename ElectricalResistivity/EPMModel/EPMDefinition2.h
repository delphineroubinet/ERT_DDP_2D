/*
 * EPMDefinition.h
 *
 *  Created on: Apr 25, 2013
 *      Author: delphineroubinet
 */

#ifndef EPMDEFINITION_H_
#define EPMDEFINITION_H_

#include "../Utilitaries/Storage/UtilitaryTabular.h"
#include "EPMComputation.h"


// class to evaluate potential in Equivalent Porous Medium
class EPMSystem2{
public:
	// matrix and vector of the linear system
	double** matrix_syst;
	double* vector_syst;
	// spatial discretization
	int Nx;
	int Ny;
	double delta_x;
	double delta_y;
	// domain properties
	double **porous_cond; // conductivity of the porous domain
	// boundary conditions of the domain
	BoundaryConditionsEPM bc_def_epm;
	SourceTermsEPM source_terms_epm;
	std::vector<std::pair<int,int> > fract_indices;	// indices of the meshes corresponding to a projected fracture
	ublas_matrix potential;
public:
	EPMSystem2(){};
	EPMSystem2(Parameters,Domain,bool modif_bc=false,bool option_hydro=false,bool option_matrix_cond_file=false);
	virtual ~EPMSystem2(){};
	void DefinitionLinearSystem(int,int,std::string);
	ublas_matrix PotentialComputation();
	void SourceTermsImplementation();
};

EPMVisu PotentialComputationEPM2(Parameters,Domain,double,double,bool modif_bc=false,bool option_hydro=false,bool option_matrix_cond_file=false);
void TopographyData2(Parameters,double**);


#endif /* EPMDEFINITION_H_ */
