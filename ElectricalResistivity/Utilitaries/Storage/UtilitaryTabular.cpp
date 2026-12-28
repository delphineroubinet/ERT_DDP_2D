/*
 * UtilitaryTabular.cpp
 *
 *  Created on: Oct 26, 2017
 *      Author: delphineroubinet
 */

#include "UtilitaryTabular.h"

using namespace std;

void InitializationMatrix(int Nx,int Ny,double value,double** tab){
	for (int i=0;i<Nx;i++){
		for (int j=0;j<Ny;j++){
			tab[i][j]=value;
		}
	}
}

void InitializationVector(int Nx,double value,double* vect){
	for (int i=0;i<Nx;i++){
		vect[i]=value;
	}
}
