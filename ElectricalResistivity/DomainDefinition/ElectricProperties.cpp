/*
 * ElectricProperties.cpp
 *
 *  Created on: Apr 22, 2013
 *      Author: delphineroubinet
 */

#include "ElectricProperties.h"

/************************************/
// Functions for ElectricProperties //
/************************************/
ElectricProperties::ElectricProperties(){}
ElectricProperties::~ElectricProperties(){}
ElectricProperties::ElectricProperties(FractureMesh fract_mesh,double cond_fract){
	length=fract_mesh.ReturnLength();
	aperture=fract_mesh.aperture;
	conductivity=cond_fract;
}
double ElectricProperties::ReturnTransmissivity(){
	double rho=1e6; // fluid density
	double g=9.8; // gravity
	double mu=1; // fluid dynamic viscosity
	return rho*g*std::pow(aperture,3)/(12*mu);
}




