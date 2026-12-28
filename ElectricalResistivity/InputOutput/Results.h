/*
 * Results.h
 *
 *  Created on: Jun 29, 2012
 *      Author: delphine
 */

#ifndef RESULTS_H_
#define RESULTS_H_

#include "../InputOutput/Parameters.h"
#include "../DFNModel/NetworkMeshes.h"
#include "../Utilitaries/Storage/UblasStructures.h"
#include <map>
#include <string>


class Results{
public:
	// Output file
	std::string output_file;	// file name to write results
	std::string output_file1;	// file name to write results
	// DFN Generation results
	NetworkMeshes net_meshes;
	// Polar permeability
	std::map<double,double> map_perm;
	// Flow with discretization
	std::map<int,double> map_res1;
	std::map<int,double> map_res2;
	std::map<int,double> map_res3;
	ublas_matrix res1;
	ublas_vector res2;
public:
	Results(){};
	virtual ~Results(){};
	////////////////////////////////
	// Results for DFN Generation //
	////////////////////////////////
	Results(std::string,NetworkMeshes);
	Results(std::string,std::map<double,double>);
	Results(std::string,std::vector<double>,std::vector<double>);
	Results(std::string,std::map<std::pair<double,double>,double>);
	Results(std::string,double,std::map<double,double>);
	Results(std::string,std::map<int,double>);
	Results(std::string,ublas_matrix);
	Results(std::string,ublas_vector);
	Results(std::string,std::string,std::map<int,double>,std::map<int,double>,std::map<int,double>);
	void WriteDFNDefinition();
	Results(std::string,NetworkMeshes,ublas_vector);
	Results(std::string,SubNetworkMap,ublas_vector,double,int);
	void post_processing(std::string,std::map<int,double>);
};


#endif /* RESULTS_H_ */
