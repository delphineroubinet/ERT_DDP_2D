/*
 * Parameters.h
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#ifndef PARAMETERS_H_
#define PARAMETERS_H_

enum{INFINITE_MATRIX,FINITE_MATRIX};

#include "BoundaryConditions.h"
#include "../Utilitaries/Storage/UtilitaryStorage.h"

#include <string>
#include <fstream>
#include <map>


/*******************************/
/* Functions for DDPParameters */
/*******************************/
class DiscretizationParameters{
public:
	int Nx;
	int Ny;
	int nb_div; //alternative definition
	int nb_seed; //alternative definition
public:
	DiscretizationParameters(){};
	~DiscretizationParameters(){};
	DiscretizationParameters(int,int);
	double ReturnDeltax(double);
	double ReturnDeltay(double);
};

/*******************************/
/* Functions for DFNParameters */
/*******************************/
class DFNParameters{
public:
	BoundaryConditionsDFN bc_map; // map<node index, boundary conditions>
	double power_law_exp;
	double percolation_param;
	double fract_aperture;
	double fract_conductivity;
	double fract_length;
	int seed;
	int nb_fract;
	std::string generation_option;
public:
	DFNParameters(){};
	~DFNParameters(){};
	DFNParameters(BoundaryConditionsDFN bc_map_){bc_map=bc_map_;};
};

/********************************/
/* Functions for SimuParameters */
/********************************/
class SimuParameters{
public:
	std::string simu_option;
	std::string model_option;
	DFNParameters DFN_param;
	DiscretizationParameters DDP_param;
	DiscretizationParameters EPM_param;
	BoundaryConditionsDef bc_map;
	BoundaryConditionsDef bc_map_hydro;
	SourceTermsDef source_terms;
	int nb_angle_step;	// number of angle step for ellipse permeability computation
public:
	SimuParameters();
	SimuParameters(std::string,std::string);
	~SimuParameters(){};
};

/**********************************/
/* Functions for DomainParameters */
/**********************************/
class DomainParameters{
public:
	double Lx;	// domain size in the longitudinal direction
	double Ly;	// domain size in the transversal direction
	double mat_cond; // matrix electrical conductivity
	double mat_perm; // matrix permeability
public:
	DomainParameters();
	DomainParameters(std::string);
	~DomainParameters(){};
};

/*********************************/
/* Functions for FilesParameters */
/*********************************/
class FilesParameters{
public:
	std::string code_path;
	std::string input_path;
	std::string output_path;
	std::string file_name_simu;
	std::string file_name_domain;
	std::string file_name_DFN;
	std::string file_name_bc;
	std::string file_name_electrode_position;
	std::string output_file1;
	std::string output_file2;
	std::string output_file3;
	std::string output_file4;
	std::string output_file5;
	std::string output_file6;
	std::string output_file7;
public:
	FilesParameters();
	~FilesParameters(){};
};

/****************************/
/* Functions for Parameters */
/****************************/
class Parameters{
public:
	FilesParameters files_param;
	DomainParameters domain_param;
	SimuParameters simu_param;
public:
	Parameters();
	~Parameters(){};
};

std::map<double,double> ReadFileQeff(std::string);


#endif /* PARAMETERS_H_ */
