/*
 * ERTExperiments.h
 *
 *  Created on: 2 août 2017
 *      Author: delphineroubinet
 */

#ifndef ERTEXPERIMENTS_ERTEXPERIMENTS_H_
#define ERTEXPERIMENTS_ERTEXPERIMENTS_H_

#include "../InputOutput/Parameters.h"
#include "../DomainDefinition/Domain.h"
#include "../Utilitaries/Visualization/VisuStructures.h"

EPMVisu ERT_Experiments(Parameters,Domain,bool,std::pair<int,int>&);
std::map<int,std::pair<double,double> > ReadElectrodesPosition(Parameters,bool);


#endif /* ERTEXPERIMENTS_ERTEXPERIMENTS_H_ */
