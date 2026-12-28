/*
 * DDPStudies.h
 *
 *  Created on: Apr 29, 2013
 *      Author: delphineroubinet
 */

#ifndef DDPSTUDIES_H_
#define DDPSTUDIES_H_

#include "../Utilitaries/Visualization/VisuStructures.h"
#include "../EPMModel/EPMDefinition.h"


EPMDFNVisu PotentialComputationDDP(Parameters,Domain,double,double,bool,bool,bool,std::pair<int,int>&);
EPMDFNVisu PotentialComputationDDP(Parameters,Domain,double,double);
void ConductivityPlotDDP(Parameters,Domain);
void ArchieDDP1(Parameters,Domain);
void ArchieDDP2(Parameters,Domain);
void ArchieDDP3(Parameters,Domain,DFNVisu&);
void ExchangeCoeffStudy(Parameters,Domain,EPMVisu&,double&);
double ComputeFMFlowMesh(EPMSystem,ublas_matrix,int,int,int,int,double);
void ExchangeCoeffBlockScale(EPMSystem,ublas_matrix,double,double&,double&);
void ExchangeStudy(Parameters,Domain,int,int);
//void ExchangeStudy2(Parameters,Domain);
void ComputationSumFMExchange(std::map<int,Domain>,SubNetworkMap,std::map<int,EPMSystem>,double,std::map<int,double>&,std::map<int,double>&);
void ConductivityPlotEPMDFN(Parameters,Domain);
void PotentialStudy(Parameters,Domain,int,int);

double ComputeFMFlowMesh(ublas_matrix,ublas_matrix,int,int,int,int,double);
void FlowComputationDDP(Parameters,Domain);

#endif /* DDPSTUDIES_H_ */
