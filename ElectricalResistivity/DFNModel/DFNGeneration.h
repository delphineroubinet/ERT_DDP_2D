/*
 * DFNGeneration.h
 *
 *  Created on: Apr 23, 2013
 *      Author: delphineroubinet
 */

#ifndef DFNGENERATION_H_
#define DFNGENERATION_H_

#include "../DFNModel/NetworkMeshes.h"
#include "../Utilitaries/Visualization/VisuStructures.h"


DFNVisu DFNGenerationVisu(Parameters,Domain);
NetworkMeshes DFNGeneration(Parameters,Domain);
NetworkMeshes DFNGenerationParallel(Domain,FractureFamilyMap,std::string intersection_option="intersection");
NetworkMeshes DFNGenerationParallelMaxime(Domain,FractureFamilyMap,std::string intersection_option="intersection");
void DivideDomain(pointcpp<double>,pointcpp<double>,int,double,double,NetworkMeshes&);
NetworkMeshes DFNGenerationSierpinski(Domain,double,double,int,int,int,std::string,std::string intersection_option="intersection");
std::vector<Domain> DivideSierpinskiDomain(pointcpp<double>,int,double,double,double,double,NetworkMeshes&);
void AddFracture(FractureMesh&,NetworkMeshes&);
void Border_Definition(FluxPoint2D,NetworkMeshes&);
NetworkMeshes DFNGenerationSugarBox(Domain,double,double,double);
NetworkMeshes DFNGenerationRandom(Domain,double,double,double,double,int,std::string intersection_option="intersection");
NetworkMeshes DFNGenerationRandomDeBonne(Domain,double,double,double,double,int,double,int,std::string intersection_option="intersection");
NetworkMeshes DFNGenerationRandomDeBonneWithIntersections(Domain,double,double,double,double,int,double,int);
NetworkMeshes DFNGenerationRandomWithIntersections(Domain,double,double,double,double,int,double Lmin=-1,double Lmax=-1);
double UpdateDFNGenerationRandomWithIntersections(NetworkMeshes&,double,double,double,double,double,double,double);
double UpdateDFNGenerationRandomWithIntersectionsWithRandomValues(NetworkMeshes&,double,double,double,double,double,double,double,std::vector<double>&,std::vector<double>&);
double UpdateDFNGenerationRandomWithIntersectionsThreshold(NetworkMeshes&,Parameters,double,double,double,double,double);
double UpdateDFNGenerationRandomWithIntersectionsThresholdWithRandomValues(NetworkMeshes&,Parameters,double,double,double,double,double,std::vector<double>);
void AddFractureRandomWithIntersections(NetworkMeshes&,double,double,double,double,double);
NetworkMeshes DFNGenerationRandomSPPumping1(Domain,double,double,double,double,int);
NetworkMeshes DFNGenerationRandomSPPumping2(Domain,double,double,double,double,int);
NetworkMeshes DFNGenerationRandomSPPumpingGeo(Domain,double,double,double,double,double,double,double,int,std::string intersection_option="intersection");
NetworkMeshes DFNGenerationRandomWithIntersectionsThreshold(Parameters param,Domain,double,double,double,double,double,double&);
NetworkMeshes DFNGenerationParallelBorder(Domain,double aperture,double conductivity,std::string intersection_option="intersection");
NetworkMeshes DFNGenerationRandomSingle(Domain,double,double,double,int,int,std::string intersection_option="intersection");

NetworkMeshes DFNRotation(NetworkMeshes,double);
bool DFNExtraction(NetworkMeshes&,double);
bool DFNExtractionNotCentered(NetworkMeshes&,double);
bool DFNExtractionNotCenteredBis(NetworkMeshes&,double,double,double,double);
void ComputeIntersections(NetworkMeshes&);
void SearchIntersection(int,FractureMesh,NetworkMeshes&,std::set<int>&);
void IntersectionSearchRecursive(std::set<int>,NetworkMeshes&);
void IntersectionSearchSequential(std::set<int>,NetworkMeshes&);

void DFNModif1(NetworkMeshes&);
void DFNModif2(NetworkMeshes&,CgalPoint2D);

double ReturnRandomNumberUniform(std::vector<double>&,std::vector<double>&);

#endif /* DFNGENERATION_H_ */
