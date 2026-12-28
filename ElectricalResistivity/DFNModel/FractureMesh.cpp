/*
 * FractureMesh.cpp
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */


#include "FractureMesh.h"
#include <boost/math/special_functions/erf.hpp>

using namespace std;


FractureMesh::FractureMesh(FluxPoint2D p_ori_,FluxPoint2D p_tar_,double velocity_,double aperture_,int mesh_index_,std::vector<int> neigh_meshes_){
	p_ori = p_ori_;
	p_tar = p_tar_;
	velocity = velocity_;
	aperture = aperture_;
	mesh_index = mesh_index_;
	neigh_meshes = neigh_meshes_;
}

FractureMesh::FractureMesh(FluxPoint2D p_ori_,FluxPoint2D p_tar_,double aperture_,double cond_fract_,int mesh_index_){
	p_ori = p_ori_;
	p_tar = p_tar_;
	aperture = aperture_;
	conductivity=cond_fract_;
	mesh_index = mesh_index_;
}

FractureMesh::FractureMesh(FluxPoint2D p_ori_,FluxPoint2D p_tar_,double aperture_,double cond_fract_){
	p_ori = p_ori_;
	p_tar = p_tar_;
	aperture = aperture_;
	conductivity=cond_fract_;
}

FractureMesh::FractureMesh(Segment2D seg,double aperture_,double cond_fract_){
	p_ori=FluxPoint2D(seg.source());
	p_tar=FluxPoint2D(seg.target());
	aperture = aperture_;
	conductivity=cond_fract_;
}

FractureMesh::FractureMesh(Segment2D seg,double aperture_){
	p_ori=FluxPoint2D(seg.source());
	p_tar=FluxPoint2D(seg.target());
	aperture = aperture_;
}

FractureMesh::FractureMesh(FluxPoint2D p_ori_,FluxPoint2D p_tar_,double aperture_){
	p_ori = p_ori_;
	p_tar = p_tar_;
	aperture = aperture_;
}

// fracture length
double FractureMesh::ReturnLength(){
	return CGAL::sqrt(CGAL::squared_distance(this->p_ori.p,this->p_tar.p));
}

CgalPoint2D FractureMesh::ReturnCenter(){
	Segment2D seg_mesh(p_ori.p,p_tar.p);
	return seg_mesh.center;
}

double FractureMesh::ReturnAngle(){
	Segment2D seg_mesh(p_ori.p,p_tar.p);
	return seg_mesh.get_orientation();
}

Segment2D FractureMesh::ReturnSegment(){
	Segment2D seg_mesh(p_ori.p,p_tar.p);
	return seg_mesh;
}

double FractureMesh::ReturnTransmissivity(){
	return RHO*G*std::pow(aperture,3)/(12*MU);
	// expression for a tube
	//return RHO*G*std::pow(aperture*0.5,2)/(8.*MU);
}

double FractureMesh::ReturnConductance(){
	return RHO*G*std::pow(aperture,2)/(12*MU);
}

double FractureMesh::ReturnPermeability(){
	return std::pow(aperture,2)/12.;
}

/*double FractureMesh::ReturnQeff(map<double,double> Qeff_Fractures){
	for (map<double,double>::iterator it1=Qeff_Fractures.begin();it1!=Qeff_Fractures.end();it1++){
		map<double,double>::iterator it2=it1;it2++;
		if (it1->first<aperture&&aperture<=it2->first){
			return (it2->second-it1->second)*(aperture-it1->first)/(it2->first-it1->first)+it1->second;
		}
	}
	cout << "WARNING in ReturnQeff (FractureMesh.cpp): value not found" << endl;
	return -1;
}*/
double FractureMesh::ReturnQeff(){
	if (aperture==5e-4){return 5.7*1e-4;}
	else if (aperture==1e-3){return 1.4*1e-4;}
	else if (aperture==2e-3){return 3.6*1e-5;}
	else if (aperture==3e-3){return 1.4*1e-5;}
	else if (aperture==4e-3){return 9.1*1e-6;}
	else if (aperture==5e-3){return 5.7*1e-6;}
	else if (aperture==1e-2){return 1.4*1e-6;}
	cout << "WARNING in ReturnQeff (FractureMesh.cpp): value not found" << endl;
	return -1;
}

double FractureMesh::ReturnFlowVelocityNormal(int node_index){
	if (p_ori.index==node_index){return velocity;}
	if (p_tar.index==node_index){return -velocity;}
	cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): node not found" << endl;
	return -1;
}

