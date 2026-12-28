/*
 * DFNGeneration.cpp
 *
 *  Created on: Apr 23, 2013
 *      Author: delphineroubinet
 */

#include <set>
#include "DFNGeneration.h"
#include "../Utilitaries/Storage/UtilitaryStorage.h"
#include "../Utilitaries/Constantes.h"
#include "../RngStream/rngstream.h"
#include "../InputOutput/Results.h"

using namespace std;

DFNVisu DFNGenerationVisu(Parameters param,Domain domain){
	// DFN definition
	//NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option,"no_intersection");
	NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option,"intersection");
	//NetworkMeshes net_mesh(domain,param,param.simu_param.simu_option);

	//double i=6.0;
	//DFNExtractionNotCentered(net_mesh,domain.domain_size_x()/i);

	//net_mesh=DFNRotation(net_mesh,PI/4);
	//cout << "EXTRACTION" << endl;
	//DFNExtraction(net_mesh,0.5*domain.domain_size_x());
	//param.domain_param.Lx=param.domain_param.Lx*0.5;

	// DFN writing
	//Results results(param.files_param.output_path+param.files_param.output_file1,net_mesh);
	// DFN visualization
	return DFNVisu(param.domain_param.Lx,param.domain_param.Ly,net_mesh,DFN);
}

NetworkMeshes DFNGeneration(Parameters param,Domain domain){
	return NetworkMeshes(domain,param,param.simu_param.simu_option);
	//return NetworkMeshes(domain,param,param.simu_param.simu_option,"no_intersection");
}

void Border_Definition(FluxPoint2D pt_inter,NetworkMeshes& net_mesh){
	string border=net_mesh.domain.ReturnBorder(pt_inter.p);
	if (border!=NO_BORDER){net_mesh.border_map[pt_inter.index]=border;}
	net_mesh.nodes_map[pt_inter.index]=pt_inter.p;
}

void AddFracture(FractureMesh& frac_mesh,NetworkMeshes& net_mesh){
	// indices determination
	int cpt_index=net_mesh.cpt_inter;
	// definition of extremity numbering
	int cpt1=net_mesh.ReturnIndex(frac_mesh.p_ori.p),cpt2=net_mesh.ReturnIndex(frac_mesh.p_tar.p);
	if (cpt1==-1){cpt1=cpt_index+1;cpt_index++;}
	if (cpt2==-1){cpt2=cpt_index+1;cpt_index++;}
	// fracture definition
	FluxPoint2D pt1(frac_mesh.p_ori.p,cpt1),pt2(frac_mesh.p_tar.p,cpt2);
	FractureMesh new_fract(pt1,pt2,frac_mesh.aperture,frac_mesh.conductivity,net_mesh.meshes.size());
	frac_mesh=new_fract;
	net_mesh.meshes.push_back(new_fract);
	// boundary conditions update
	net_mesh.cpt_inter=cpt_index;
	Border_Definition(pt1,net_mesh);
	Border_Definition(pt2,net_mesh);
}

void DivideDomain(pointcpp<double> pt_min,pointcpp<double> pt_max,int nb_division,double aperture,double conductivity,NetworkMeshes& net_mesh){
	// variables
	FractureMesh frac_mesh;
	double x_current=pt_min.i,y_current=pt_min.j,x_min=pt_min.i,y_min=pt_min.j,x_max=pt_max.i,y_max=pt_max.j;
	double fract_spacing_x=(pt_max.i-pt_min.i)/nb_division,fract_spacing_y=(pt_max.j-pt_min.j)/nb_division;
	// creation of the horizontal fractures
	for (int i=0;i<nb_division-1;i++){
		y_current+=fract_spacing_y;
		frac_mesh=FractureMesh(FluxPoint2D(x_min,y_current),FluxPoint2D(x_max,y_current),aperture,conductivity);
		AddFracture(frac_mesh,net_mesh);
	}
	// addition of the vertical fractures
	for (int i=0;i<nb_division-1;i++){
		x_current+=fract_spacing_x;
		frac_mesh=FractureMesh(FluxPoint2D(x_current,y_min),FluxPoint2D(x_current,y_max),aperture,conductivity);
		AddFracture(frac_mesh,net_mesh);
	}
}

bool IntersectionSearch(int vect_mesh_index,FractureMesh fract1,NetworkMeshes& net_mesh){
	FractureMesh fract2,new_fract1,new_fract2,new_fract3,new_fract4;
	Segment2D seg1=fract1.ReturnSegment(),seg2;CgalPoint2D inter;FluxPoint2D pt_inter;
	int cpt_inter=net_mesh.cpt_inter,cpt_current;
	bool intersection=false;
	for (size_t j=0;j<net_mesh.meshes.size();j++){
		bool new_node=false;
		if (vect_mesh_index!=j){
			// 2.2. Second segment definition
			fract2=net_mesh.meshes[j];
			seg2=fract2.ReturnSegment();
			// 2.3. Check if there is intersection
			CGAL::Object result=CGAL::intersection(seg1,seg2);
			// if there is intersection
			if (!seg1.IdenticExtremities(seg2.source())&&!seg1.IdenticExtremities(seg2.target())&&CGAL::assign(inter,result)){
				// intersection definition
				cpt_current=net_mesh.ReturnIndex(inter);
				if (cpt_current==-1){cpt_current=cpt_inter+1;new_node=true;}
				pt_inter=FluxPoint2D(inter,cpt_current);
				// define the potential new subsegments from the first and second fracture
				new_fract1=FractureMesh(fract1.p_ori,pt_inter,fract1.aperture,fract1.conductivity);
				new_fract2=FractureMesh(pt_inter,fract1.p_tar,fract1.aperture,fract1.conductivity);
				new_fract3=FractureMesh(fract2.p_ori,pt_inter,fract2.aperture,fract1.conductivity);
				new_fract4=FractureMesh(pt_inter,fract2.p_tar,fract2.aperture,fract1.conductivity);
				// check if it is a real new intersection
				int cpt_true_inter=0;
				if (new_fract1.ReturnLength()>EPSILON){cpt_true_inter++;}
				if (new_fract2.ReturnLength()>EPSILON){cpt_true_inter++;}
				if (new_fract3.ReturnLength()>EPSILON){cpt_true_inter++;}
				if (new_fract4.ReturnLength()>EPSILON){cpt_true_inter++;}
				if (cpt_true_inter>=3){intersection=true;}
				// if it is -> addition of the new subsegments
				if (intersection){
					if (new_fract1.ReturnLength()>EPSILON){
						net_mesh.meshes[vect_mesh_index]=new_fract1;net_mesh.meshes[vect_mesh_index].mesh_index=vect_mesh_index;
						if (new_fract2.ReturnLength()>EPSILON){net_mesh.meshes.push_back(new_fract2);net_mesh.meshes[net_mesh.meshes.size()-1].mesh_index=net_mesh.meshes.size()-1;}
					}
					else{net_mesh.meshes[vect_mesh_index]=new_fract2;}
					if (new_fract3.ReturnLength()>EPSILON){
						net_mesh.meshes[j]=new_fract3;net_mesh.meshes[j].mesh_index=j;
						if (new_fract4.ReturnLength()>EPSILON){net_mesh.meshes.push_back(new_fract4);net_mesh.meshes[net_mesh.meshes.size()-1].mesh_index=net_mesh.meshes.size()-1;}
					}
					else{net_mesh.meshes[j]=new_fract4;net_mesh.meshes[j].mesh_index=j;}
					if (new_node){cpt_inter++;}
					break;
				}
			}
		}
	}
	// 3. Update network values
	net_mesh.cpt_inter=cpt_inter;
	return intersection;
}

void ComputeIntersections(NetworkMeshes& net_mesh){
	// 1. Variables
	bool intersection=true;
	// 2. Loop on fracture mesh until there is no undefined intersection
	while (intersection){
		intersection=false;
		for (size_t i=0;i<net_mesh.meshes.size();i++){
			// 2.1. First segment definition
			intersection=IntersectionSearch(i,net_mesh.meshes[i],net_mesh);
			if (intersection){break;}
		}
	}
}

// Divide radomly few blocks of the domain and return the list of the divided blocks
vector<Domain> DivideSierpinskiDomain(pointcpp<double> domain_min,int nb_division,double fract_spacing_x,double fract_spacing_y,double aperture,double conductivity,NetworkMeshes& net_mesh){
	// Parameters
	set<int> index_domain_list;int index;pair<int,int> indices;
	vector<Domain> Domain_list;
	// for each domain to divide
	for (int j=0;j<nb_division;j++){
		// Pick the domain to divide
		index=(int)(rand()/(double)RAND_MAX*nb_division*nb_division);
		while (index_domain_list.find(index)!=index_domain_list.end()){
			index=(int)(rand()/(double)RAND_MAX*nb_division*nb_division);
		}
		index_domain_list.insert(index);
		// determine its extremities
		indices=return_indices(index,nb_division);
		pointcpp<double> pt_min_current(domain_min.i+indices.first*fract_spacing_x,domain_min.j+indices.second*fract_spacing_y),
				pt_max_current(domain_min.i+(indices.first+1)*fract_spacing_x,domain_min.j+(indices.second+1)*fract_spacing_y);
		Domain_list.push_back(Domain(pt_min_current,pt_max_current));
		// divide it
		DivideDomain(pt_min_current,pt_max_current,nb_division,aperture,conductivity,net_mesh);
	}
	return Domain_list;
}

// Define Sierpinski structures (whole horizontal and vertical fractures)
NetworkMeshes DFNGenerationSierpinski(Domain domain,double aperture,double conductivity,int nb_division,int level_division,int seed,string option,string intersection_option){
	// 0. Variables
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	pointcpp<double> pt_min_init=domain.min_pt,pt_max_init=domain.max_pt;
	srand(seed);
	// 1. First domain division
	DivideDomain(pt_min_init,pt_max_init,nb_division,aperture,conductivity,net_mesh);
	// 2. Next domain division
	vector<Domain> divided_domains;divided_domains.push_back(domain);
	for (int i=1;i<level_division;i++){
		// division of the domain
		vector<Domain> new_divided_domains,current_divided_domains;
		for (vector<Domain>::iterator it1=divided_domains.begin();it1!=divided_domains.end();it1++){
			double fract_spacing_x=(it1->max_pt.i-it1->min_pt.i)/nb_division,fract_spacing_y=(it1->max_pt.j-it1->min_pt.j)/nb_division;
			current_divided_domains=DivideSierpinskiDomain(it1->min_pt,nb_division,fract_spacing_x,fract_spacing_y,aperture,conductivity,net_mesh);
			new_divided_domains.insert(new_divided_domains.end(),current_divided_domains.begin(),current_divided_domains.end());
		}
		divided_domains=new_divided_domains;
	}
	// 3. Intersections determination
	if (option==POTENTIAL_COMPUTATION&&intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationParallel(Domain domain,FractureFamilyMap fract_family_map,string intersection_option){
	// 1. Variables
	Domain init_domain=domain;
	domain=Domain(2*domain.domain_size_x(),2*domain.domain_size_y());
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	FractureMesh frac_mesh;
	pointcpp<double> pt_min=domain.min_pt,pt_max=domain.max_pt;
	double x_min=pt_min.i,x_max=pt_max.i,aperture,conductivity,Lx=domain.domain_size_x(),Ly=domain.domain_size_y();
	int fracture_nb;
	// 2. Creation of fracture network for each family
	for (FractureFamilyMap::iterator it1=fract_family_map.begin();it1!=fract_family_map.end();it1++){
		NetworkMeshes sub_net_mesh;sub_net_mesh.domain=domain;
		fracture_nb=it1->second.fracture_nb;aperture=it1->second.aperture;conductivity=it1->second.conductivity;
		double y_current,fract_spacing;
		// 2.1. Fracture equally distributed in the domain
		if (it1->second.fract_spacing==-1){
			y_current=pt_min.j;
			fract_spacing=(pt_max.j-pt_min.j)/(fracture_nb+1);
		}
		else{
			fract_spacing=it1->second.fract_spacing;
			y_current=(Ly-fract_spacing*(fracture_nb-1))*0.5-fract_spacing;
		}
		// 2.1. Addition of the given number of fractures
		for (int i=0;i<fracture_nb;i++){
			y_current+=fract_spacing;
			//frac_mesh=FractureMesh(FluxPoint2D(x_min,y_current),FluxPoint2D(x_max,y_current),aperture,conductivity);
			frac_mesh=FractureMesh(FluxPoint2D(x_min-Lx,y_current),FluxPoint2D(x_max+Lx,y_current),aperture,conductivity);
			AddFracture(frac_mesh,sub_net_mesh);
		}
		if (intersection_option=="intersection"){
			ComputeIntersections(sub_net_mesh);
		}
		// 2.2. Rotation of the domain depending of the fracture angle
		sub_net_mesh=DFNRotation(sub_net_mesh,it1->second.ReturnAngleRadian());
		// 2.3. Addition to the global network
		for (vector<FractureMesh>::iterator it2=sub_net_mesh.meshes.begin();it2!=sub_net_mesh.meshes.end();it2++){
			AddFracture(*it2,net_mesh);
		}
		if (intersection_option=="intersection"){
			ComputeIntersections(net_mesh);
		}
	}
	if (!DFNExtraction(net_mesh,init_domain.domain_size_x())){cout << "PROBLEM in DFNGenerationParallel: domain extraction failed" << endl;}
	return net_mesh;
}

NetworkMeshes DFNGenerationParallelMaxime(Domain domain,FractureFamilyMap fract_family_map,string intersection_option){
	// 1. Variables
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	FractureMesh frac_mesh;
	pointcpp<double> pt_min=domain.min_pt,pt_max=domain.max_pt;
	double aperture,conductivity,Lx=domain.domain_size_x(),Ly=domain.domain_size_y();
	int fracture_nb;
	// 2. Creation of fracture network for each family
	for (FractureFamilyMap::iterator it1=fract_family_map.begin();it1!=fract_family_map.end();it1++){
		NetworkMeshes sub_net_mesh;sub_net_mesh.domain=domain;
		fracture_nb=it1->second.fracture_nb;aperture=it1->second.aperture;conductivity=it1->second.conductivity;
		double y_current,fract_spacing;
		// 2.1. Fracture equally distributed in the domain
		fract_spacing=it1->second.fract_spacing;
		y_current=(Ly-fract_spacing*(fracture_nb-1))*0.5-fract_spacing;
		// 2.1. Addition of the given number of fractures
		for (int i=0;i<fracture_nb;i++){
			y_current+=fract_spacing;
			Segment2D seg(CgalPoint2D(Uniform()*Lx,y_current),it1->second.fract_length,it1->second.fracture_angle);
			frac_mesh=FractureMesh(seg,-1,-1);
			AddFracture(frac_mesh,sub_net_mesh);
		}
		// 2.3. Addition to the global network
		for (vector<FractureMesh>::iterator it2=sub_net_mesh.meshes.begin();it2!=sub_net_mesh.meshes.end();it2++){
			AddFracture(*it2,net_mesh);
		}
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationParallelBorder(Domain domain,double aperture,double conductivity,string intersection_option){
	// 1. Variables
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	FractureMesh frac_mesh;
	pointcpp<double> pt_min=domain.min_pt,pt_max=domain.max_pt;
	//double x_min=pt_min.i+EPSILON,x_max=pt_max.i-EPSILON,y_min=pt_min.j+EPSILON,y_max=pt_max.j-EPSILON;
	double epsilon=0;//domain.domain_size_x()*0.1;
	double x_min=pt_min.i+epsilon,x_max=pt_max.i-epsilon,y_min=pt_min.j,y_max=pt_max.j;
	// 2. Creation of fracture network for each family
	NetworkMeshes sub_net_mesh;sub_net_mesh.domain=domain;
	// 2.1. Left border
	//x_min=x_min+domain.domain_size_x()*0.5;x_max=x_max+domain.domain_size_x()*0.5;
	frac_mesh=FractureMesh(FluxPoint2D(x_min,y_min),FluxPoint2D(x_min,y_max),aperture,conductivity);
	AddFracture(frac_mesh,sub_net_mesh);
	// 2.2. Right border
	/*frac_mesh=FractureMesh(FluxPoint2D(x_max,y_min),FluxPoint2D(x_max,y_max),aperture,conductivity);
	AddFracture(frac_mesh,sub_net_mesh);*/

	if (intersection_option=="intersection"){
		ComputeIntersections(sub_net_mesh);
	}
	// 2.3. Addition to the global network
	for (vector<FractureMesh>::iterator it2=sub_net_mesh.meshes.begin();it2!=sub_net_mesh.meshes.end();it2++){
		AddFracture(*it2,net_mesh);
	}
	if (intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationRandomSingle(Domain domain,double fract_aperture,double fract_conductivity,double fract_length, int seed, int nb_fract, string intersection_option){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();
	srand(seed);
	for (size_t i=0;i<nb_fract;i++){
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		AddFracture(frac_mesh,net_mesh);
	}
	if (intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

// generates a DFN composed of parallel fractures spacing out by the distance d
NetworkMeshes DFNGenerationSugarBox(Domain domain,double fract_spacing,double aperture,double conductivity){
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	FractureMesh frac_mesh;
	vector<FractureMesh> new_meshes;
	// 0. Parameters
	double i_min=domain.min_pt.i,j_min=domain.min_pt.j,i_current,j_current;
	double L=domain.max_pt.i-i_min;
	// number of fractures
	int N=(int)(L/fract_spacing)+1;
	// 1. Fracture definition
	int index=-1;
	// creation of the horizontal fractures
	for (size_t j=0;j<N;j++){
		j_current=j_min+j*fract_spacing;
		index++;
		for (size_t i=0;i<N-1;i++){
			i_current=i_min+i*fract_spacing;
			frac_mesh=FractureMesh(FluxPoint2D(i_current,j_current,index),FluxPoint2D(i_current+fract_spacing,j_current,index+1),aperture,conductivity);
			new_meshes.push_back(frac_mesh);
			index+=1;
		}
	}
	net_mesh.meshes=new_meshes;
	// addition of the vertical fractures
	CgalPoint2D p1,p2;int index1,index2;
	for (size_t i=0;i<N;i++){
		i_current=i_min+i*fract_spacing;
		for (size_t j=0;j<N-1;j++){
			j_current=j_min+j*fract_spacing;
			// determination of the corresponding point
			p1=CgalPoint2D(i_current,j_current),p2=CgalPoint2D(i_current,j_current+fract_spacing);
			// look for the point in the existing fractures
			index1=net_mesh.ReturnIndex(p1);index2=net_mesh.ReturnIndex(p2);
			// addition of the corresponding fracture
			frac_mesh=FractureMesh(FluxPoint2D(p1,index1),FluxPoint2D(p2,index2),aperture,conductivity);
			new_meshes.push_back(frac_mesh);
		}
	}
	net_mesh.meshes=new_meshes;
	return net_mesh;
}

// generate DFN with where fracture length is defined by a power law and fracture density by a percolation parameter
NetworkMeshes DFNGenerationRandom(Domain domain,double a,double percolation_param,double fract_aperture_init,double fract_conductivity,int seed,string intersection_option){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double density=0,fract_length,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();double fract_aperture;
	double Lmax=Lx,Lmin=1e-1;double value;
	srand(seed);
	while (density<percolation_param){
		if (a==-1){fract_length=Lmin+Uniform()*(Lmax-Lmin);}
		else{
			fract_length=pow(Uniform(),1./(1-a));
		}
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		fract_aperture=fract_aperture_init;
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
			density+=seg.length*seg.length/(Lx*Ly);
		}
	}
	if (intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

// generate DFN from laws used in geothermal studies (explained in Gisladottir et al., 2016, extracted from Watanabe and Takahashi (1995))
NetworkMeshes DFNGenerationRandomSPPumpingGeo(Domain domain,double C,double r0,double D,double theta1,double theta2,double fract_aperture,double fract_conductivity,int seed,string intersection_option){
	NetworkMeshes net_mesh;net_mesh.domain=domain;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y(),fract_length,angle;
	if (Lx!=Ly){cout << "WARNING in DFNGenerationRandomSPPumpingGeo: DFN generation implemented for a square domain" << endl;}
	CgalPoint2D fract_center;Segment2D seg;FractureMesh frac_mesh;
	// conversion theta from degrees to radians
	theta1=theta1*PI/180;theta2=theta2*PI/180;
	int Nf=ceil(C/pow(r0,D));srand(seed);
	for (int i=2;i<=Nf;i++){	// count for the fracture added below for the pumping
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		fract_length=Lx*pow(C/(double)i,1.0/D);
		if (Uniform()<0.5){angle=theta1;}
		else{angle=theta2;}
		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
		}
	}
	// Addition of the fracture in which the pumping is applied
	// to avoid that the fracture is on a matrix border
	/*cout << "WARNING: ADDITION OF THE FRACTURE IN WHICH THE PUMPING IS APPLIED" << endl;
	cout << "WARNING: MODIFICATION OF THE APERTURE OF THIS FRACTURE: 2e-3" << endl;
	fract_aperture=2e-3;
	fract_center=CgalPoint2D(0.5*Lx+domain.min_pt.i,0.5*Ly+domain.min_pt.j);
	angle=theta1;fract_length=2*Lx;
	seg=Segment2D(fract_center,fract_length,angle);
	if (domain.SegmentIntersectDomain(seg,seg)){
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
		}
	}
	// Second fracture
	angle=theta2;fract_length=1e-4;
	seg=Segment2D(fract_center,fract_length,angle);
	if (domain.SegmentIntersectDomain(seg,seg)){
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
		}
	}*/

	if (intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationRandomDeBonne(Domain domain,double Lmin,double Lmax,double bmin,double bmax,int nb_fract,double fract_conductivity,int seed,string intersection_option){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double cpt_nb_fract=0,fract_length,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();double fract_aperture;
	srand(seed);
	while (cpt_nb_fract<nb_fract){

		if (0<=cpt_nb_fract&&cpt_nb_fract<=199){angle=2.8;}
		else if (200<=cpt_nb_fract&&cpt_nb_fract<=299){angle=1.5;}
		else if (300<=cpt_nb_fract&&cpt_nb_fract<=399){angle=0.9;}
		else {angle=Uniform()*2*PI;}

		fract_length=Lmin+Uniform()*(Lmax-Lmin);
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		fract_aperture=bmin+Uniform()*(bmax-bmin);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		AddFracture(frac_mesh,net_mesh);
		cpt_nb_fract++;
	}
	if (intersection_option=="intersection"){
		ComputeIntersections(net_mesh);
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationRandomDeBonneWithIntersections(Domain domain,double Lmin,double Lmax,double bmin,double bmax,int nb_fract,double fract_conductivity,int seed){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;int cpt_nb_fract=0; double fract_length,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();double fract_aperture;
	srand(seed);
	while (cpt_nb_fract<nb_fract){
		fract_aperture=pow(10.,log10(bmin) + Uniform()*(log10(bmax)-log10(bmin)));
		fract_length=Lmin+Uniform()*(Lmax-Lmin);

		if (Uniform()<0.5){angle=30*PI/180;}
		else{angle=120*PI/180;}

		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		seg=Segment2D(fract_center,fract_length,angle);

		domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);

		if (frac_mesh.ReturnLength()>=Lmin){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			cpt_nb_fract++;
		}
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationRandomWithIntersections(Domain domain,double a,double percolation_param,double fract_aperture_init,double fract_conductivity,int seed,double Lmin,double Lmax){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double density=0,fract_length,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();double fract_aperture;
	srand(seed);
	while (density<percolation_param){
		if (a==-1){fract_length=Lmin+Uniform()*(Lmax-Lmin);}
		else{
			if (Lmin==-1){fract_length=pow(Uniform(),1./(1-a));}	// relative fracture length associated with a relative domain size
			else{fract_length=Lmin*pow(Uniform(),1./(1-a));}	// real fracture length associated with a real domain size
		}

		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		fract_aperture=fract_aperture_init;
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			density+=seg.length*seg.length/(Lx*Ly);
		}
	}
	return net_mesh;
}

double UpdateDFNGenerationRandomWithIntersections(NetworkMeshes& net_mesh,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax,double perc_param_init,double perc_param_max){
	FractureMesh frac_mesh;Segment2D seg;
	double perc_param_current=perc_param_init,fract_length,angle;CgalPoint2D fract_center;
	double Lx=net_mesh.domain.domain_size_x(),Ly=net_mesh.domain.domain_size_y();
	while (perc_param_current<perc_param_max){
		if (a==-1){fract_length=Lmin+Uniform()*(Lmax-Lmin);}
		else{
			if (Lmin==-1){fract_length=pow(Uniform(),1./(1-a));}	// relative fracture length associated with a relative domain size
			else{fract_length=Lmin*pow(Uniform(),1./(1-a));}	// real fracture length associated with a real domain size
		}
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		net_mesh.domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchSequential(list_vect_mesh_index,net_mesh);
			perc_param_current+=seg.length*seg.length/(Lx*Ly);
		}
	}
	return perc_param_current;
}

double UpdateDFNGenerationRandomWithIntersectionsWithRandomValues(NetworkMeshes& net_mesh,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax,double perc_param_init,double perc_param_max,vector<double>& random_values,vector<double>& new_random_values){
	FractureMesh frac_mesh;Segment2D seg;double rand_nb,rand_nb1;
	double perc_param_current=perc_param_init,fract_length,angle;CgalPoint2D fract_center;
	double Lx=net_mesh.domain.domain_size_x(),Ly=net_mesh.domain.domain_size_y();
	while (perc_param_current<perc_param_max){
		if (a==-1){
			rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
			fract_length=Lmin+rand_nb*(Lmax-Lmin);
		}
		else{
			if (Lmin==-1){
				rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
				fract_length=pow(rand_nb,1./(1-a));
			}	// relative fracture length associated with a relative domain size
			else{
				rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
				fract_length=Lmin*pow(rand_nb,1./(1-a));
			}	// real fracture length associated with a real domain size
		}
		rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
		rand_nb1=ReturnRandomNumberUniform(random_values,new_random_values);
		fract_center=CgalPoint2D(rand_nb*Lx,rand_nb1*Ly);
		rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
		angle=rand_nb*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		net_mesh.domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchSequential(list_vect_mesh_index,net_mesh);
			perc_param_current+=seg.length*seg.length/(Lx*Ly);
		}
	}
	return perc_param_current;
}

double ReturnRandomNumberUniform(vector<double>& random_values,vector<double>& new_random_values){
	double rand_nb;
	if (random_values.empty()){
		rand_nb=Uniform();
		new_random_values.push_back(rand_nb);
	}
	else{
		rand_nb=*random_values.begin();
		random_values.erase(random_values.begin());
		new_random_values.push_back(rand_nb);
	}
	return rand_nb;
}

void AddFractureRandomWithIntersections(NetworkMeshes& net_mesh,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax){
	FractureMesh frac_mesh;Segment2D seg;
	double fract_length,angle;CgalPoint2D fract_center;
	double Lx=net_mesh.domain.domain_size_x(),Ly=net_mesh.domain.domain_size_y();
	bool added_fract=false;
	while (!added_fract){
		if (a==-1){fract_length=Lmin+Uniform()*(Lmax-Lmin);}
		else{
			if (Lmin==-1){fract_length=pow(Uniform(),1./(1-a));}	// relative fracture length associated with a relative domain size
			else{fract_length=Lmin*pow(Uniform(),1./(1-a));}	// real fracture length associated with a real domain size
		}
		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		net_mesh.domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			added_fract=true;
		}
	}
}

NetworkMeshes DFNGenerationRandomSPPumping1(Domain domain,double a,double percolation_param,double fract_aperture_init,double fract_conductivity,int seed){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double density=0,fract_length,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();double fract_aperture;
	srand(seed);

	double L_new=Lx;
	Domain new_domain(L_new,L_new);
	net_mesh.domain=new_domain;
	double Lx_new=new_domain.domain_size_x(),Ly_new=new_domain.domain_size_y();

	if (a==-1){
		cout << "WARNING: CASE NOT IMPLEMENTED" << endl;
	}

	bool extract=false;
	if (Lx!=Lx_new){extract=true;}

	bool add_fract_pumping=true;double length_large_fract=120;
	// Add two fractures for the pumping option
	if (add_fract_pumping){
		cout << "WARNING: ADDITION OF ADDITIONAL FRACTURES IN DFNGENERATIONRANDOM" << endl;
		// First fracture
		fract_length=length_large_fract;

		// to avoid that the fracture is on a matrix border
		fract_center=CgalPoint2D(0.5*Lx_new+new_domain.min_pt.i,0.5*Ly_new+new_domain.min_pt.j);
		angle=0;
		seg=Segment2D(fract_center,fract_length,angle);
		if (new_domain.SegmentIntersectDomain(seg,seg)){
			cout << "WARNING: MODIF APERTURE MAIN FRACTURE IN DFNGENERATIONRANDOM" << endl;
			fract_aperture=2e-3;
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
				density+=seg.length*seg.length/(Lx_new*Ly_new);
			}
		}
		// Second fracture
		angle=PI*0.5;fract_length=1e-4;fract_aperture=1e-3;
		fract_center=CgalPoint2D(0.5*Lx_new+new_domain.min_pt.i,0.5*Ly_new+new_domain.min_pt.j);
		seg=Segment2D(fract_center,fract_length,angle);

		if (new_domain.SegmentIntersectDomain(seg,seg)){
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
			}
		}
	ComputeIntersections(net_mesh);
	DFNModif2(net_mesh,fract_center);
	}

	if (!extract){
		while (density<percolation_param){
			fract_length=pow(Uniform(),1./(1-a));
			fract_center=CgalPoint2D(Uniform()*Lx_new,Uniform()*Ly_new);
			angle=Uniform()*2*PI;
			seg=Segment2D(fract_center,fract_length,angle);
			new_domain.SegmentIntersectDomain(seg,seg);
			fract_aperture=fract_aperture_init;
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
				set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
				IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
				density+=seg.length*seg.length/(Lx_new*Ly_new);
			}
		}
	}
	else{
		while (density<percolation_param){
			fract_length=pow(Uniform(),1./(1-a));
			fract_center=CgalPoint2D(Uniform()*Lx_new,Uniform()*Ly_new);
			angle=Uniform()*2*PI;
			seg=Segment2D(fract_center,fract_length,angle);
			new_domain.SegmentIntersectDomain(seg,seg);
			fract_aperture=fract_aperture_init;
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
				density+=seg.length*seg.length/(Lx_new*Ly_new);
			}
		}
	}
	return net_mesh;
}

NetworkMeshes DFNGenerationRandomSPPumping2(Domain domain,double a,double percolation_param,double fract_aperture_init,double fract_conductivity,int seed){
	NetworkMeshes net_mesh;net_mesh.domain=domain;FractureMesh frac_mesh;
	Segment2D seg;double density=0,fract_length,angle;CgalPoint2D fract_center;
	double Lx_total=domain.domain_size_x(),Ly_total=domain.domain_size_y();double fract_aperture;
	srand(seed);

	double L_simu_fract=Lx_total,L_fract_domain=L_simu_fract;//L_fract_domain=0.9*L_simu_fract;
	Domain new_domain(L_fract_domain,L_fract_domain);
	net_mesh.domain=new_domain;

	if (a==-1){
		cout << "WARNING: CASE NOT IMPLEMENTED" << endl;
	}

	bool add_fract_pumping=true;double length_large_fract=110;
	// Add two fractures for the pumping option
	if (add_fract_pumping){
		cout << "WARNING: ADDITION OF ADDITIONAL FRACTURES IN DFNGENERATIONRANDOM" << endl;
		// First fracture
		fract_length=length_large_fract;
		fract_center=CgalPoint2D(0.5*L_fract_domain,0.5*L_fract_domain);
		angle=0;
		seg=Segment2D(fract_center,fract_length,angle);
		if (new_domain.SegmentIntersectDomain(seg,seg)){
			fract_aperture=fract_aperture_init;
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
				density+=seg.length*seg.length/(L_fract_domain*L_fract_domain);
			}
		}
		// Second fracture
		//angle=PI*0.5;fract_length=1e-4;
		angle=PI*0.5;fract_length=10;
		fract_center=CgalPoint2D(0.5*L_fract_domain,0.5*L_fract_domain);
		seg=Segment2D(fract_center,fract_length,angle);
		if (new_domain.SegmentIntersectDomain(seg,seg)){
			frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_mesh);
			}
		}
	}
	ComputeIntersections(net_mesh);
	DFNModif2(net_mesh,fract_center);

	while (density<percolation_param){
		fract_length=pow(Uniform(),1./(1-a));
		fract_center=CgalPoint2D(Uniform()*L_fract_domain,Uniform()*L_fract_domain);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		new_domain.SegmentIntersectDomain(seg,seg);
		fract_aperture=fract_aperture_init;
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		AddFracture(frac_mesh,net_mesh);
		set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
		IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
		density+=seg.length*seg.length/(L_fract_domain*L_fract_domain);
	}

	net_mesh.domain=domain;
	if (L_fract_domain!=L_simu_fract){
		net_mesh.TranslateX(0.5*(Lx_total-L_fract_domain),0.5*(Lx_total-L_fract_domain),0.5*(Lx_total+L_fract_domain));
		net_mesh.TranslateY(0.5*(Lx_total-L_fract_domain),0.5*(Lx_total-L_fract_domain),0.5*(Lx_total+L_fract_domain));
		net_mesh.border_map.clear();
	}

	return net_mesh;
}

double UpdateDFNGenerationRandomWithIntersectionsThreshold(NetworkMeshes & net_mesh,Parameters param,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax){
	NetworkMeshes net_mesh_test;FractureMesh frac_mesh;
	Segment2D seg;double fract_length=0,angle;CgalPoint2D fract_center;
	double Lx=net_mesh.domain.domain_size_x(),Ly=net_mesh.domain.domain_size_y();
	set<int> node_list; double perc_threshold=0;
	bool continu_generation=true;
	while (continu_generation){

		if (a==-1){fract_length=Lmin+Uniform()*(Lmax-Lmin);}
		else{
			if (Lmin==-1){fract_length=pow(Uniform(),1./(1-a));}	// relative fracture length associated with a relative domain size
			else{fract_length=Lmin*pow(Uniform(),1./(1-a));}	// real fracture length associated with a real domain size
		}

		fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
		angle=Uniform()*2*PI;
		seg=Segment2D(fract_center,fract_length,angle);
		net_mesh.domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>=EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			perc_threshold+=seg.length*seg.length/(Lx*Ly);
		}
		// test the connectivity
		node_list=net_mesh.return_connected_nodes();
		if (!node_list.empty()){
			net_mesh_test=net_mesh.return_network_from_nodes(node_list);
			node_list=net_mesh_test.return_nodes_from_velocity(param,EPSILON);
			if (!node_list.empty()){
				net_mesh_test=net_mesh_test.return_network_from_nodes(node_list);
				if (net_mesh_test.connected(param,EPSILON)){continu_generation=false;}
			}
		}
	}
	return perc_threshold;
}

double UpdateDFNGenerationRandomWithIntersectionsThresholdWithRandomValues(NetworkMeshes & net_mesh,Parameters param,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax,vector<double> random_values){
	NetworkMeshes net_mesh_test;FractureMesh frac_mesh;vector<double> new_random_values;double rand_nb,rand_nb1;
	Segment2D seg;double fract_length=0,angle;CgalPoint2D fract_center;
	double Lx=net_mesh.domain.domain_size_x(),Ly=net_mesh.domain.domain_size_y();
	set<int> node_list; double perc_threshold=0;
	bool continu_generation=true;
	while (continu_generation){

		if (a==-1){
			rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
			fract_length=Lmin+rand_nb*(Lmax-Lmin);
		}
		else{
			if (Lmin==-1){
				rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
				fract_length=pow(rand_nb,1./(1-a));
			}// relative fracture length associated with a relative domain size
			else{
				rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
				fract_length=Lmin*pow(rand_nb,1./(1-a));
			}	// real fracture length associated with a real domain size
		}

		rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
		rand_nb1=ReturnRandomNumberUniform(random_values,new_random_values);
		fract_center=CgalPoint2D(rand_nb*Lx,rand_nb1*Ly);

		rand_nb=ReturnRandomNumberUniform(random_values,new_random_values);
		angle=rand_nb*2*PI;

		seg=Segment2D(fract_center,fract_length,angle);
		net_mesh.domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>=EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			perc_threshold+=seg.length*seg.length/(Lx*Ly);
		}
		// test the connectivity
		node_list=net_mesh.return_connected_nodes();
		if (!node_list.empty()){
			net_mesh_test=net_mesh.return_network_from_nodes(node_list);
			node_list=net_mesh_test.return_nodes_from_velocity(param,EPSILON);
			if (!node_list.empty()){
				net_mesh_test=net_mesh_test.return_network_from_nodes(node_list);
				if (net_mesh_test.connected(param,EPSILON)){continu_generation=false;}
			}
		}
	}
	return perc_threshold;
}

NetworkMeshes DFNGenerationRandomWithIntersectionsThreshold(Parameters param,Domain domain,double a,double fract_aperture,double fract_conductivity,double Lmin,double Lmax,double& perc_threshold){
	NetworkMeshes net_mesh,net_mesh_test;net_mesh.domain=domain;FractureMesh frac_mesh;double rand_nb,rand_nb1;
	Segment2D seg;double fract_length=0,angle;CgalPoint2D fract_center;
	double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();
	set<int> node_list; perc_threshold=0;
	bool continu_generation=true;
	while (continu_generation){

		if (a==-1){
			rand_nb=Uniform();
			fract_length=Lmin+rand_nb*(Lmax-Lmin);
			cout << "rand_nb = " << rand_nb << endl;
		}
		else{
			if (Lmin==-1){
				rand_nb=Uniform();
				fract_length=pow(rand_nb,1./(1-a));
				cout << "rand_nb = " << rand_nb << endl;
			}	// relative fracture length associated with a relative domain size
			else{
				rand_nb=Uniform();
				fract_length=Lmin*pow(rand_nb,1./(1-a));
				cout << "rand_nb = " << rand_nb << endl;
			}	// real fracture length associated with a real domain size
		}

		rand_nb=Uniform();rand_nb1=Uniform();
		fract_center=CgalPoint2D(rand_nb*Lx,rand_nb1*Ly);
		cout << "rand_nb = " << rand_nb << endl;
		cout << "rand_nb = " << rand_nb1 << endl;

		rand_nb=Uniform();
		angle=rand_nb*2*PI;
		cout << "rand_nb = " << rand_nb << endl;

		seg=Segment2D(fract_center,fract_length,angle);
		domain.SegmentIntersectDomain(seg,seg);
		frac_mesh=FractureMesh(seg,fract_aperture,fract_conductivity);
		if (frac_mesh.ReturnLength()>=EPSILON){
			AddFracture(frac_mesh,net_mesh);
			set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_mesh.meshes.size()-1);
			IntersectionSearchRecursive(list_vect_mesh_index,net_mesh);
			perc_threshold+=seg.length*seg.length/(Lx*Ly);
		}
		// test the connectivity
		node_list=net_mesh.return_connected_nodes();
		if (!node_list.empty()){
			net_mesh_test=net_mesh.return_network_from_nodes(node_list);
			node_list=net_mesh_test.return_nodes_from_velocity(param,EPSILON);
			if (!node_list.empty()){
				net_mesh_test=net_mesh_test.return_network_from_nodes(node_list);
				if (net_mesh_test.connected(param,EPSILON)){continu_generation=false;}
			}
		}
	}
	cout << "percolation threshold = " << perc_threshold << endl;
	return net_mesh;
}

void IntersectionSearchRecursive(set<int> list_vect_mesh_index,NetworkMeshes& net_mesh){
	set<int> new_vect_mesh_index;
	for (set<int>::iterator it=list_vect_mesh_index.begin();it!=list_vect_mesh_index.end();it++){
		SearchIntersection(*it,net_mesh.meshes[*it],net_mesh,new_vect_mesh_index);
	}
	if (!new_vect_mesh_index.empty()){
		IntersectionSearchRecursive(new_vect_mesh_index,net_mesh);
	}
}

void IntersectionSearchSequential(set<int> list_vect_mesh_index,NetworkMeshes& net_mesh){
	while (!list_vect_mesh_index.empty()){
		set<int> current_vect_mesh_index,new_vect_mesh_index;
		for (set<int>::iterator it=list_vect_mesh_index.begin();it!=list_vect_mesh_index.end();it++){
			SearchIntersection(*it,net_mesh.meshes[*it],net_mesh,new_vect_mesh_index);
			current_vect_mesh_index.insert(new_vect_mesh_index.begin(),new_vect_mesh_index.end());
		}
		list_vect_mesh_index=current_vect_mesh_index;
	}
}


void SearchIntersection(int vect_mesh_index,FractureMesh fract1,NetworkMeshes& net_mesh,set<int>& new_vect_mesh_index){
	bool intersection=false;
	FractureMesh fract2,new_fract1,new_fract2,new_fract3,new_fract4;
	Segment2D seg1=fract1.ReturnSegment(),seg2;CgalPoint2D inter;FluxPoint2D pt_inter;
	int cpt_inter=net_mesh.cpt_inter,cpt_current;
	//CGAL::Object result;

	for (size_t j=0;j<net_mesh.meshes.size();j++){
		bool new_node=false;
		// 2.2. Second segment definition
		fract2=net_mesh.meshes[j];
		seg2=fract2.ReturnSegment();
		// 2.3. Check if there is intersection
		//result=CGAL::intersection(seg1,seg2);
		// if there is intersection
		//if (!seg1.IdenticExtremities(seg2.source())&&!seg1.IdenticExtremities(seg2.target())&&CGAL::assign(inter,result)){
		if (seg1.intersection(seg2,inter)&&!seg1.IdenticExtremities(seg2.source())&&!seg1.IdenticExtremities(seg2.target())){
			// intersection definition
			cpt_current=net_mesh.ReturnIndex(inter);
			if (cpt_current==-1){cpt_current=cpt_inter+1;new_node=true;}
			pt_inter=FluxPoint2D(inter,cpt_current);
			// define the potential new subsegments from the first and second fracture
			new_fract1=FractureMesh(fract1.p_ori,pt_inter,fract1.aperture,fract1.conductivity);
			new_fract2=FractureMesh(pt_inter,fract1.p_tar,fract1.aperture,fract1.conductivity);
			new_fract3=FractureMesh(fract2.p_ori,pt_inter,fract2.aperture,fract1.conductivity);
			new_fract4=FractureMesh(pt_inter,fract2.p_tar,fract2.aperture,fract1.conductivity);

			// check if it is a real new intersection
			int cpt_true_inter=0;

			/*if (new_fract1.ReturnLength()>EPSILON){cpt_true_inter++;}
			if (new_fract2.ReturnLength()>EPSILON){cpt_true_inter++;}
			if (new_fract3.ReturnLength()>EPSILON){cpt_true_inter++;}
			if (new_fract4.ReturnLength()>EPSILON){cpt_true_inter++;}
			if (cpt_true_inter>=3){intersection=true;}*/
			if (new_fract1.ReturnLength()>EPSILON&&new_fract2.ReturnLength()>EPSILON&&new_fract3.ReturnLength()>EPSILON&&new_fract4.ReturnLength()>EPSILON){
				cpt_true_inter=4;
				intersection=true;
			}
			else{cout << "WARNING in SearchIntersection (DFNGeneration.cpp): one fracture segment is ignored" << endl;}

			// if it is -> addition of the new subsegments
			if (intersection){
				if (new_fract1.ReturnLength()>EPSILON){
					net_mesh.meshes[vect_mesh_index]=new_fract1;
					new_vect_mesh_index.insert(vect_mesh_index);
					if (new_fract2.ReturnLength()>EPSILON){
						net_mesh.meshes.push_back(new_fract2);
						new_vect_mesh_index.insert(net_mesh.meshes.size()-1);
					}
				}
				else{
					net_mesh.meshes[vect_mesh_index]=new_fract2;
					new_vect_mesh_index.insert(vect_mesh_index);
				}
				if (new_fract3.ReturnLength()>EPSILON){
					net_mesh.meshes[j]=new_fract3;
					if (new_fract4.ReturnLength()>EPSILON){
						net_mesh.meshes.push_back(new_fract4);
					}
				}
				else{net_mesh.meshes[j]=new_fract4;}
				if (new_node){cpt_inter++;}
				break;
			}
		}
	}
	// 3. Update network values
	net_mesh.cpt_inter=cpt_inter;
}


/********************************************************/
// Functions to manipulate and modify fracture networks //
/********************************************************/

// Return the fracture network rotated of the angle current_angle relatively to the domain center
NetworkMeshes DFNRotation(NetworkMeshes init_net_mesh,double current_angle){
	// 1. Variables
	NetworkMeshes new_net_mesh(init_net_mesh.domain,init_net_mesh.cpt_inter,init_net_mesh.inter_list);
	vector<FractureMesh> init_meshes=init_net_mesh.meshes,new_meshes;FractureMesh current_fract,new_fract;
	CgalPoint2D pt1,pt2;
	double Lx=init_net_mesh.domain.domain_size_x(),Ly=init_net_mesh.domain.domain_size_y();
	// 2. Loop on the fractures of the initial fracture network
	for (int i=0;i<init_meshes.size();i++){
		// 2.1. Current fracture definition
		current_fract=init_meshes[i];new_fract=current_fract;
		// 2.2. New fracture determination
		// Extremities definition and translation (relatively to the domain center instead of the left bottom corner)
		pt1=CgalPoint2D(current_fract.p_ori.p.x()-Lx*0.5,current_fract.p_ori.p.y()-Ly*0.5);
		pt2=CgalPoint2D(current_fract.p_tar.p.x()-Lx*0.5,current_fract.p_tar.p.y()-Ly*0.5);
		// Extremities rotation
		//Transformation rotate(CGAL::ROTATION,sin(current_angle),cos(current_angle));
		//pt1=rotate(pt1);pt2=rotate(pt2);
		//cout << "WARNING in DFNRotation (DFNGeneration.cpp): lines commented -> no rotation" << endl;
		pt1=rotation(pt1,current_angle);pt2=rotation(pt2,current_angle);
		// Translation to go back to the initial reference
		pt1=CgalPoint2D(pt1.x()+Lx*0.5,pt1.y()+Ly*0.5);
		pt2=CgalPoint2D(pt2.x()+Lx*0.5,pt2.y()+Ly*0.5);
		// Fracture addition to the new network
		new_fract.p_ori.p=pt1;new_fract.p_tar.p=pt2;
		new_meshes.push_back(new_fract);
	}
	new_net_mesh.meshes=new_meshes;
	return new_net_mesh;
}

// Return the fracture network defined from a centered extraction of the initial fracture network
bool DFNExtraction(NetworkMeshes& init_net_mesh,double extract_length){
	// 1. Variables
	NetworkMeshes new_net_mesh;vector<FractureMesh> init_meshes=init_net_mesh.meshes;
	FractureMesh current_fract,new_fract;Segment2D current_seg,new_seg;
	double init_length_x=init_net_mesh.domain.domain_size_x(),init_length_y=init_net_mesh.domain.domain_size_y();
	// 2. Definition of the new domain for a centered extraction
	Domain init_domain=init_net_mesh.domain,selected_domain;
	new_net_mesh.domain=Domain(pointcpp<double>(0,0),pointcpp<double>(extract_length,extract_length));
	double L_trans_x=0.5*init_length_x-0.5*extract_length,L_trans_y=0.5*init_length_y-0.5*extract_length;
	selected_domain=Domain(pointcpp<double>(init_length_x*0.5-extract_length*0.5,init_length_y*0.5-extract_length*0.5),pointcpp<double>(init_length_x*0.5+extract_length*0.5,init_length_y*0.5+extract_length*0.5));
	// 3. Definition of the fracture inside the new domain
	bool fracture=false;
	for (int i=0;i<init_meshes.size();i++){
		// 3.1. Current fracture definition
		current_fract=init_meshes[i];current_seg=current_fract.ReturnSegment();
		if (selected_domain.SegmentIntersectDomain(current_seg,new_seg)){
			new_seg=Segment2D(Translate(new_seg.source(),-L_trans_x,-L_trans_y),Translate(new_seg.target(),-L_trans_x,-L_trans_y));
			new_fract=FractureMesh(new_seg,current_fract.aperture,current_fract.conductivity);
			if (new_fract.ReturnLength()>0){
				AddFracture(new_fract,new_net_mesh);
				set<int> list_vect_mesh_index;list_vect_mesh_index.insert(new_net_mesh.meshes.size()-1);
				IntersectionSearchRecursive(list_vect_mesh_index,new_net_mesh);
			}
			fracture=true;
		}
	}
	// 4. Intersection computation in the new domain
	//ComputeIntersections(new_net_mesh);
	init_net_mesh=new_net_mesh;
	return fracture;
}

// Return the fracture network defined from a centered extraction of the initial fracture network
bool DFNExtractionNotCentered(NetworkMeshes& init_net_mesh,double extract_length){
	// 1. Variables
	NetworkMeshes new_net_mesh;vector<FractureMesh> init_meshes=init_net_mesh.meshes;
	FractureMesh current_fract,new_fract;Segment2D current_seg,new_seg;
	double init_length_x=init_net_mesh.domain.domain_size_x(),init_length_y=init_net_mesh.domain.domain_size_y();
	// 2. Definition of the new domain for a centered extraction
	Domain init_domain=init_net_mesh.domain;
	new_net_mesh.domain=Domain(pointcpp<double>(0,0),pointcpp<double>(extract_length,extract_length));
	// 3. Definition of the fracture inside the new domain
	bool fracture=false;
	for (int i=0;i<init_meshes.size();i++){
		// 3.1. Current fracture definition
		current_fract=init_meshes[i];current_seg=current_fract.ReturnSegment();
		if (new_net_mesh.domain.SegmentIntersectDomain(current_seg,new_seg)){
			new_fract=FractureMesh(new_seg,current_fract.aperture,current_fract.conductivity);
			if (new_fract.ReturnLength()>0){AddFracture(new_fract,new_net_mesh);}
			fracture=true;
		}
	}
	// 4. Intersection computation in the new domain
	ComputeIntersections(new_net_mesh);
	init_net_mesh=new_net_mesh;
	return fracture;
}

// Return the fracture network defined from a centered extraction of the initial fracture network
bool DFNExtractionNotCenteredBis(NetworkMeshes& init_net_mesh,double positionx1, double positionx2,double positiony1, double positiony2){
	// 1. Variables
	NetworkMeshes new_net_mesh;vector<FractureMesh> init_meshes=init_net_mesh.meshes;
	FractureMesh current_fract,new_fract;Segment2D current_seg,new_seg;
	double init_length_x=init_net_mesh.domain.domain_size_x(),init_length_y=init_net_mesh.domain.domain_size_y();
	// 2. Definition of the new domain for a centered extraction
	Domain init_domain=init_net_mesh.domain;
	new_net_mesh.domain=Domain(pointcpp<double>(positionx1,positiony1),pointcpp<double>(positionx2,positiony2));
	double L_trans_x=positionx1,L_trans_y=positiony1;
	// 3. Definition of the fracture inside the new domain
	bool fracture=false;
	for (int i=0;i<init_meshes.size();i++){
		// 3.1. Current fracture definition
		current_fract=init_meshes[i];current_seg=current_fract.ReturnSegment();
		if (new_net_mesh.domain.SegmentIntersectDomain(current_seg,new_seg)){
			new_seg=Segment2D(Translate(new_seg.source(),-L_trans_x,-L_trans_y),Translate(new_seg.target(),-L_trans_x,-L_trans_y));
			new_fract=FractureMesh(new_seg,current_fract.aperture,current_fract.conductivity);
			if (new_fract.ReturnLength()>0){AddFracture(new_fract,new_net_mesh);}
			fracture=true;
		}
	}
	// 4. Intersection computation in the new domain
	ComputeIntersections(new_net_mesh);
	init_net_mesh=new_net_mesh;
	return fracture;
}

void DFNModif1(NetworkMeshes& fracture_network){

	// modification of the aperture for the second horizontal fracture
	/*for (int i=0;i<fracture_network.meshes.size();i++){
		if (fracture_network.meshes[i].p_ori.p.x()==0.5&&fracture_network.meshes[i].p_ori.p.y()==0.5
				&&fracture_network.meshes[i].p_tar.p.x()==1&&fracture_network.meshes[i].p_tar.p.y()==0.5){
			fracture_network.meshes[i].aperture=0.5*fracture_network.meshes[i].aperture;
		}
	}*/

	// remove the vertical fractures
	vector<FractureMesh> new_meshes;
	// definition mesh1
	FractureMesh mesh1=fracture_network.meshes[0];
	mesh1.mesh_index=0;
	mesh1.p_ori.index=0;
	mesh1.p_tar.index=2;
	vector<int> neigh_mesh1;neigh_mesh1.push_back(1);
	mesh1.neigh_meshes=neigh_mesh1;
	// definition mesh2
	FractureMesh mesh2=fracture_network.meshes[2];
	mesh2.mesh_index=1;
	mesh2.p_ori.index=2;
	mesh2.p_tar.index=1;
	vector<int> neigh_mesh2;neigh_mesh2.push_back(0);
	mesh2.neigh_meshes=neigh_mesh2;

	new_meshes.push_back(mesh1);
	new_meshes.push_back(mesh2);
	fracture_network.meshes=new_meshes;

	fracture_network.cpt_inter=2;

	BordersMap new_border_map;new_border_map[0]=LEFT_BORDER;new_border_map[1]=RIGHT_BORDER;
	fracture_network.border_map=new_border_map;
	NodesMap new_nodes_map;
	new_nodes_map[0]=fracture_network.nodes_map[0];
	new_nodes_map[1]=fracture_network.nodes_map[1];
	new_nodes_map[2]=CgalPoint2D(0.5,0.5);
	//new_nodes_map[2]=CgalPoint2D(5,5);
	fracture_network.nodes_map=new_nodes_map;

	std::set<int> new_inter_list;
	new_inter_list.insert(0);
	new_inter_list.insert(1);
	new_inter_list.insert(2);
	fracture_network.inter_list=new_inter_list;
}

void DFNModif2(NetworkMeshes& fracture_network,CgalPoint2D frac_center){

	// remove the vertical fractures
	vector<FractureMesh> new_meshes;
	// definition mesh1
	FractureMesh mesh1=fracture_network.meshes[0];
	mesh1.mesh_index=0;
	mesh1.p_ori.index=0;
	mesh1.p_tar.index=2;
	vector<int> neigh_mesh1;neigh_mesh1.push_back(1);
	mesh1.neigh_meshes=neigh_mesh1;
	// definition mesh2
	FractureMesh mesh2=fracture_network.meshes[2];
	mesh2.mesh_index=1;
	mesh2.p_ori.index=2;
	mesh2.p_tar.index=1;
	vector<int> neigh_mesh2;neigh_mesh2.push_back(0);
	mesh2.neigh_meshes=neigh_mesh2;

	new_meshes.push_back(mesh1);
	new_meshes.push_back(mesh2);
	fracture_network.meshes=new_meshes;

	fracture_network.cpt_inter=2;

	NodesMap new_nodes_map;
	new_nodes_map[0]=fracture_network.nodes_map[0];
	new_nodes_map[1]=fracture_network.nodes_map[1];
	new_nodes_map[2]=frac_center;
	fracture_network.nodes_map=new_nodes_map;

	std::set<int> new_inter_list;
	new_inter_list.insert(0);
	new_inter_list.insert(1);
	new_inter_list.insert(2);
	fracture_network.inter_list=new_inter_list;
}
