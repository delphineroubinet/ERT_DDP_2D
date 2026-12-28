/*
 * DFNComputation.h
 *
 *  Created on: Apr 22, 2013
 *      Author: delphineroubinet
 */

#ifndef DFNCOMPUTATION_H_
#define DFNCOMPUTATION_H_

#include "../DFNModel/NetworkMeshes.h"
#include "../DFNModel/DFNGeneration.h"
#include "../InputOutput/Parameters.h"
#include "../InputOutput/Results.h"
#include "../Utilitaries/Math/LinearSystem.h"
#include "../Utilitaries/Visualization/VisuStructures.h"
#include "../Utilitaries/Storage/Structures.h"


DFNVisu PotentialComputationDFN(Parameters,Domain);
double PotentialComputationDFNFlow(Parameters,Domain,NetworkMeshes);
BoundaryConditionsDFN ReturnBoundCondDFN(Domain,BoundaryConditionsDef,BordersMap,NodesMap);
ublas_vector DFNComputationClassic(NetworkMeshes,BoundaryConditionsDFN);
ublas_vector DFNComputationClassic(NetworkMeshes,BoundaryConditionsDFN,SourceTermDFN,std::string option="conductivity",std::set<int> connected_nodes=std::set<int>());
//ublas_vector DFNComputationClassic(NetworkMeshes,BoundaryConditionsDFN,SourceTermDFN);//,ublas_vector);
ublas_vector ComputeFlowVelocities(NetworkMeshes&,Parameters,Domain,bool option_SP=false);
ublas_vector DFNComputationRadialDiffusion(NetworkMeshes,BoundaryConditionsDFN,double,double);
double AnalyticalSolutionFractureClassic(double,double,double,double,double);
double AnalyticalSolutionFractureMatrix(double,double,double,double,double,double);
double AnalyticalSolutionFractureRadialDiffusion(double,double,double,double,double,double,double,double);
double MetricElecFlow(double,double,double,double);
double TotalElectricCurrentDFN(Parameters,NetworkMeshes,ublas_vector,BoundaryConditionsDFN,double&);
void ArchieDFN(Parameters,Domain);


#endif /* DFNCOMPUTATION_H_ */
