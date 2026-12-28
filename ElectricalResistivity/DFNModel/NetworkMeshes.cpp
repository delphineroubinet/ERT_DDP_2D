/*
 * NetworkMeshes.cpp
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#include "NetworkMeshes.h"
#include "DFNGeneration.h"
#include "DFNComputation.h"
#include "../Utilitaries/Geometry/Critical_Operations.h"
#include "../Utilitaries/Geometry/scale.h"

#include <random>
#include <fstream>

using namespace std;


/************************************/
// Functions for FractureFamilyDesc //
/************************************/
FractureFamilyDesc::FractureFamilyDesc(){}
FractureFamilyDesc::~FractureFamilyDesc(){}
FractureFamilyDesc::FractureFamilyDesc(int fracture_nb_,double fracture_angle_,double aperture_,double conductivity_,double fract_spacing_,double fract_length_){
	fracture_nb=fracture_nb_;
	fracture_angle=fracture_angle_;
	aperture=aperture_;
	conductivity=conductivity_;
	fract_spacing=fract_spacing_;
	fract_length=fract_length_;
}
double FractureFamilyDesc::ReturnAngleRadian(){
	return PI*fracture_angle/180;
}

/*******************************/
// Functions for NetworkMeshes //
/*******************************/
NetworkMeshes::NetworkMeshes(){cpt_inter=-1;}
NetworkMeshes::~NetworkMeshes(){}
NetworkMeshes::NetworkMeshes(Domain domain_,int cpt_inter_,BordersMap border_map_){
	cpt_inter=cpt_inter_;
	border_map=border_map_;
	domain=domain_;
}
NetworkMeshes::NetworkMeshes(Domain domain_,int cpt_inter_,set<int> inter_list_){
	domain=domain_;
	cpt_inter=cpt_inter_;
	inter_list=inter_list_;
}
NetworkMeshes::NetworkMeshes(Domain domain_,Parameters& param,string option,string intersection_option, int option_seed){
	domain=domain_;
	string file_name=param.files_param.input_path+param.files_param.file_name_DFN;
	ifstream fichier(file_name.c_str());
	string generation_option;
	fichier >> generation_option;
	param.simu_param.DFN_param.generation_option=generation_option;
	if (generation_option==PARALLEL){
		int family_nb;
		fichier >> family_nb;
		FractureFamilyMap fract_family_map;
		for (int i=0;i<family_nb;i++){
			int fracture_nb;double angle,aperture,conductivity,fract_spacing;
			fichier >> fracture_nb >> angle >> aperture >> conductivity >> fract_spacing;
			fract_family_map[i]=FractureFamilyDesc(fracture_nb,angle,aperture,conductivity,fract_spacing);
		}
		NetworkMeshes net_meshes=DFNGenerationParallel(domain,fract_family_map,intersection_option);
		*this=net_meshes;
	}
	else if (generation_option==GENE_MAXIME){
		int family_nb;
		fichier >> family_nb;
		FractureFamilyMap fract_family_map;
		for (int i=0;i<family_nb;i++){
			int fracture_nb;double angle,fract_spacing,fract_length;
			fichier >> fracture_nb >> angle >> fract_spacing >> fract_length;
			fract_family_map[i]=FractureFamilyDesc(fracture_nb,angle,-1,-1,fract_spacing,fract_length);
		}
		NetworkMeshes net_meshes=DFNGenerationParallelMaxime(domain,fract_family_map,intersection_option);
		*this=net_meshes;
	}
	else if (generation_option==PARALLEL_BORDER){
		double aperture,conductivity;
		fichier >> aperture >> conductivity;
		NetworkMeshes net_meshes=DFNGenerationParallelBorder(domain,aperture,conductivity,intersection_option);
		param.simu_param.DFN_param.fract_aperture=aperture;
		param.simu_param.DFN_param.fract_conductivity=conductivity;
		*this=net_meshes;
	}
	else if (generation_option==SINGLE){
		double aperture,conductivity,length;int seed,nb_fract;
		fichier >> aperture >> conductivity >> length >> seed >> nb_fract;
		param.simu_param.DFN_param.fract_aperture=aperture;
		param.simu_param.DFN_param.fract_conductivity=conductivity;
		param.simu_param.DFN_param.fract_length=length;
		param.simu_param.DFN_param.seed=seed;
		param.simu_param.DFN_param.nb_fract=nb_fract;
		NetworkMeshes net_meshes=DFNGenerationRandomSingle(domain,aperture,conductivity,length,seed,nb_fract,intersection_option);
		*this=net_meshes;
	}
	else if (generation_option==SIERPINSKI){
		int nb_division,level_division,seed;double fract_aperture,fract_conductivity;
		fichier >> nb_division >> level_division >> seed >> fract_aperture >> fract_conductivity;
		NetworkMeshes net_meshes=DFNGenerationSierpinski(domain,fract_aperture,fract_conductivity,nb_division,level_division,seed,option,intersection_option);
		*this=net_meshes;
	}
	else if (generation_option==SUGAR_BOX){
		double fract_spacing,fract_aperture,fract_conductivity;
		fichier >> fract_spacing >> fract_aperture >> fract_conductivity;
		NetworkMeshes net_meshes=DFNGenerationSugarBox(domain,fract_spacing,fract_aperture,fract_conductivity);
		*this=net_meshes;
	}
	else if (generation_option==RANDOM){
		double power_law_exp,percolation_param,fract_aperture,fract_conductivity,Lmin,Lmax;int seed;
		fichier >> power_law_exp >> percolation_param >> fract_aperture >> fract_conductivity >> seed >> Lmin >> Lmax;
		param.simu_param.DFN_param.power_law_exp=power_law_exp;
		param.simu_param.DFN_param.percolation_param=percolation_param;
		param.simu_param.DFN_param.fract_aperture=fract_aperture;
		param.simu_param.DFN_param.fract_conductivity=fract_conductivity;
		if (option_seed==-1){
			param.simu_param.DFN_param.seed=seed;
		}
		else{
			param.simu_param.DFN_param.seed=option_seed;
			seed=option_seed;
		}

		NetworkMeshes net_meshes;
		if (percolation_param==-1){
			srand(seed);double perc_threshold;
			net_meshes=DFNGenerationRandomWithIntersectionsThreshold(param,domain,power_law_exp,fract_aperture,fract_conductivity,Lmin,Lmax,perc_threshold);
		}
		else{
			net_meshes=DFNGenerationRandomWithIntersections(domain,power_law_exp,percolation_param,fract_aperture,fract_conductivity,seed,Lmin,Lmax);
			//net_meshes=DFNGenerationRandom(domain,power_law_exp,percolation_param,fract_aperture,fract_conductivity,seed,intersection_option);
			//net_meshes=DFNGenerationRandom(domain,power_law_exp,percolation_param,fract_aperture,fract_conductivity,seed,"no_intersection");
		}
		*this=net_meshes;
	}
	else if (generation_option==RANDOM_CTRW){
		double l0,percolation_param,fract_aperture;int seed;
		fichier >> l0 >> percolation_param >> seed;
		NetworkMeshes net_meshes;net_meshes.domain=domain;FractureMesh frac_mesh;
		Segment2D seg;double density=0,fract_length,angle;CgalPoint2D fract_center;
		double Lx=domain.domain_size_x(),Ly=domain.domain_size_y();
		srand(seed);
		std::default_random_engine generator;
		std::lognormal_distribution<double> distribution(log(2e-5),0.2);
		while (density<percolation_param){
			fract_length=-l0*log(Uniform());
			fract_center=CgalPoint2D(Uniform()*Lx,Uniform()*Ly);
			angle=Uniform()*2*PI;
			seg=Segment2D(fract_center,fract_length,angle);
			domain.SegmentIntersectDomain(seg,seg);
			fract_aperture=distribution(generator);
			frac_mesh=FractureMesh(seg,fract_aperture);
			if (frac_mesh.ReturnLength()>EPSILON){
				AddFracture(frac_mesh,net_meshes);
				set<int> list_vect_mesh_index;list_vect_mesh_index.insert(net_meshes.meshes.size()-1);
				IntersectionSearchRecursive(list_vect_mesh_index,net_meshes);
				density+=seg.length*seg.length/(Lx*Ly);
			}
		}
		*this=net_meshes;
	}
	else if (generation_option==RANDOM_SP_PUMPING){
		double power_law_exp,percolation_param,fract_aperture,fract_conductivity;int seed;
		fichier >> power_law_exp >> percolation_param >> fract_aperture >> fract_conductivity >> seed;
		param.simu_param.DFN_param.fract_aperture=fract_aperture;
		param.simu_param.DFN_param.fract_conductivity=fract_conductivity;
		if (option_seed==-1){
			param.simu_param.DFN_param.seed=seed;
		}
		else{
			param.simu_param.DFN_param.seed=option_seed;
			seed=option_seed;
		}
		NetworkMeshes net_meshes=DFNGenerationRandomSPPumping1(domain,power_law_exp,percolation_param,fract_aperture,fract_conductivity,seed);
		//NetworkMeshes net_meshes=DFNGenerationRandomSPPumping2(domain,power_law_exp,percolation_param,fract_aperture,fract_conductivity,seed);
		*this=net_meshes;
	}
	else if (generation_option==RANDOM_DEBONNE){
		double Lmin,Lmax,bmin,bmax,fract_conductivity;int nb_fract,seed;
		fichier >> Lmin >> Lmax >> bmin >> bmax >> nb_fract >> fract_conductivity >> seed;
		//NetworkMeshes net_meshes=DFNGenerationRandomDeBonne(domain,Lmin,Lmax,bmin,bmax,nb_fract,fract_conductivity,seed,intersection_option);
		NetworkMeshes net_meshes=DFNGenerationRandomDeBonneWithIntersections(domain,Lmin,Lmax,bmin,bmax,nb_fract,fract_conductivity,seed);
		*this=net_meshes;
	}
	else if (generation_option==RANDOM_SP_PUMPING_GEO){
		double C,r0,D,theta1,theta2,fract_aperture,fract_conductivity;int seed;
		fichier >> C >> r0 >> D >> theta1 >> theta2 >> fract_aperture >> fract_conductivity >> seed;
		param.simu_param.DFN_param.fract_aperture=fract_aperture;
		param.simu_param.DFN_param.fract_conductivity=fract_conductivity;
		if (option_seed==-1){
			param.simu_param.DFN_param.seed=seed;
		}
		else{
			param.simu_param.DFN_param.seed=option_seed;
			seed=option_seed;
		}
		NetworkMeshes net_meshes=DFNGenerationRandomSPPumpingGeo(domain,C,r0,D,theta1,theta2,fract_aperture,fract_conductivity,seed,intersection_option);
		*this=net_meshes;
	}
	else if (generation_option==DETERMINISTIC1){
		NetworkMeshes net_mesh;net_mesh.domain=domain;
		int nb_fracture,pos1,pos2;
		string str_line, x_str, y_str;
		double fract_aperture,fract_conductivity;
		FractureMesh frac_mesh;
		fichier >> nb_fracture;
		for (int i=0;i<nb_fracture;i++){
			// definition of the segement's first extremity (coordinate and index)
			fichier >> str_line;
			pos1 = 0;
			pos1 = str_line.find("(");
			pos2 = str_line.find(",",pos1);
			x_str = str_line.substr(pos1+1,pos2-1);
			pos1 = pos2;
			pos2 = str_line.find(")",pos1);
			y_str = str_line.substr(pos1+1,pos2-pos1-1);
			FluxPoint2D p_origin(atof(x_str.c_str()),atof(y_str.c_str()));
			// definition of the segement's second extremity
			fichier >> str_line;
			pos1 = 0;
			pos1 = str_line.find("(");
			pos2 = str_line.find(",",pos1);
			x_str = str_line.substr(pos1+1,pos2-1);
			pos1 = pos2;
			pos2 = str_line.find(")",pos1);
			y_str = str_line.substr(pos1+1,pos2-pos1-1);
			FluxPoint2D p_target(atof(x_str.c_str()),atof(y_str.c_str()));
			fichier >> fract_aperture >> fract_conductivity;
			frac_mesh=FractureMesh(p_origin,p_target,fract_aperture,fract_conductivity);
			AddFracture(frac_mesh,net_mesh);
		}
		if (intersection_option=="intersection"){
			ComputeIntersections(net_mesh);
		}
		*this=net_mesh;
	}
	else if (generation_option==DETERMINISTIC2){
		NetworkMeshes net_mesh;net_mesh.domain=domain;
		int nb_fracture,pos1,pos2;
		string str_line, x_str, y_str;
		double fract_aperture,fract_angle,fract_length,fract_cond;
		FractureMesh frac_mesh;
		fichier >> nb_fracture;
		for (int i=0;i<nb_fracture;i++){
			// definition of the segement's center
			fichier >> str_line;
			pos1 = 0;
			pos1 = str_line.find("(");
			pos2 = str_line.find(",",pos1);
			x_str = str_line.substr(pos1+1,pos2-1);
			pos1 = pos2;
			pos2 = str_line.find(")",pos1);
			y_str = str_line.substr(pos1+1,pos2-pos1-1);
			CgalPoint2D center(atof(x_str.c_str()),atof(y_str.c_str()));
			// angle
			fichier >> fract_angle;
			// aperture
			fichier >> fract_aperture;
			// length
			fichier >> fract_length;
			// conductivity
			fichier >> fract_cond;
			// fracture definition
			Segment2D seg(center,fract_length,fract_angle);
			frac_mesh=FractureMesh(seg,fract_aperture,fract_cond);
			AddFracture(frac_mesh,net_mesh);
		}
		if (intersection_option=="intersection"){
			ComputeIntersections(net_mesh);
		}
		*this=net_mesh;
	}
	else if (generation_option==DETERMINISTIC3){
		string fract_file;int nb_fracture;double fract_cond;
		fichier >> nb_fracture;
		fichier >> fract_cond;
		fichier >> fract_file;
		fract_file=param.files_param.input_path+fract_file;
		ifstream fichier1(fract_file.c_str());
		if (fichier1.is_open()){
			NetworkMeshes net_mesh;net_mesh.domain=domain;
			string str_line;
			double x_str,y_str,fract_aperture,fract_angle,fract_length;
			FractureMesh frac_mesh;
			for (int i=0;i<nb_fracture;i++){
				// definition of the segement's center
				fichier1 >> x_str;
				fichier1 >> y_str;
				CgalPoint2D center(x_str,y_str);
				// angle
				fichier1 >> fract_angle;
				// aperture
				fichier1 >> fract_aperture;
				// length
				fichier1 >> fract_length;
				// fracture definition
				Segment2D seg(center,fract_length,fract_angle);
				frac_mesh=FractureMesh(seg,fract_aperture,fract_cond);
				AddFracture(frac_mesh,net_mesh);
			}
			if (intersection_option=="intersection"){
				ComputeIntersections(net_mesh);
			}
			*this=net_mesh;
			fichier1.close();
		}
		else{cout << "WARNING in NetworkMeshes (NetworkMeshes.cpp): file could not be opened" << endl;}
	}
	// for CTRW characterisation (Xiaoguang)
	else if (generation_option==DETERMINISTIC4){
		cout << "test1" << endl;
		NetworkMeshes net_mesh;net_mesh.domain=domain;
		double x1,y1,x2,y2,fract_aperture;
		FractureMesh frac_mesh;
		while (!fichier.eof()){
			fichier >> x1 >> y1 >> x2 >> y2 >> fract_aperture;
			FluxPoint2D p_origin(x1,y1+8),p_target(x2,y2+8);
			//cout << x1 << y1 << x2 << y2 << fract_aperture;
			frac_mesh=FractureMesh(p_origin,p_target,fract_aperture);
			AddFracture(frac_mesh,net_mesh);
		}
		cout << "test2" << endl;

		if (intersection_option=="intersection"){
			ComputeIntersections(net_mesh);
		}

		cout << "test3" << endl;

		*this=net_mesh;
	}
	else{cout << "WARNING in NetworkMeshes (NetworkMeshes.cpp): generation option not implemented" << endl;}
	fichier.close();
}

map<int,double> NetworkMeshes::ReturnFractureLength(){
	map<int,double> dist_length;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		dist_length[it->mesh_index]=it->ReturnLength();
	}
	return dist_length;
}

map<int,double> NetworkMeshes::ReturnFractureVelocity(){
	map<int,double> dist_length;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		dist_length[it->mesh_index]=fabs(it->velocity);
	}
	return dist_length;
}

void NetworkMeshes::NetworkMeshesFromFile(string code_path, string file_name_domain){
	// local variables
	string str_line, x_str, y_str;
	int pos1, pos2, mesh_index, nb_segment, index;
	double velocity, aperture;
	// Domain definition from files
	string file_name = code_path + "/Input/DFNFiles/";
	file_name += file_name_domain;
	ifstream fichier(file_name.c_str());
	if (fichier.is_open()){
		// number of segments to describe the fracture network
		fichier >> nb_segment;
		meshes = vector<FractureMesh>(nb_segment);
		// each line describes a segment (or mesh) composing the fracture network
		fichier >> str_line;
		for (int i=0;i<nb_segment;i++){
			// definition of the segement's first extremity (coordinate and index)
			pos1 = 0;
			pos1 = str_line.find("(");
			pos2 = str_line.find(",",pos1);
			x_str = str_line.substr(pos1+1,pos2-1);
			pos1 = pos2;
			pos2 = str_line.find(")",pos1);
			y_str = str_line.substr(pos1+1,pos2-pos1-1);
			fichier >> index;
			FluxPoint2D p_origin(atof(x_str.c_str()),atof(y_str.c_str()),index);
			// definition of the segement's second extremity
			fichier >> str_line;
			pos1 = 0;
			pos1 = str_line.find("(");
			pos2 = str_line.find(",",pos1);
			x_str = str_line.substr(pos1+1,pos2-1);
			pos1 = pos2;
			pos2 = str_line.find(")",pos1);
			y_str = str_line.substr(pos1+1,pos2-pos1-1);
			fichier >> index;
			FluxPoint2D p_target(atof(x_str.c_str()),atof(y_str.c_str()),index);
			// flow velocity of the studied segment
			fichier >> velocity;
			// segment aperture
			fichier >> aperture;
			// studied segment numbering
			fichier >> mesh_index;
			// numbering of the neighboring meshes
			vector<int> neigh_meshes;
			fichier >> str_line;
			while ((str_line.find("(")==str_line.npos)&&(!fichier.eof())){
				neigh_meshes.push_back(atoi(str_line.c_str()));
				fichier >> str_line;
			}
			// mesh affectation
			FractureMesh mesh(p_origin,p_target,velocity,aperture,mesh_index,neigh_meshes);
			this->meshes[mesh_index] = mesh;
		}}
	else{cout << "WARNING in Parameters (Parameters.cpp) : unknown file" << endl;}
	fichier.close();
}

FractureMesh NetworkMeshes::return_mesh(int mesh_ind){
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->mesh_index == mesh_ind){
			return *it;
		}
	}
	cout << "WARNING in return_mesh (NetworkMeshes.cpp): mesh number " << mesh_ind << "not found" << endl;
	return FractureMesh();
}

vector<FractureMesh> NetworkMeshes::return_mesh_from_node_ori(int node_index){
	vector<FractureMesh> mesh_list;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->p_ori.index==node_index){
			mesh_list.push_back(*it);
		}
	}
	return mesh_list;
}

// return the map of node index and a list of their corresponding fractures
NodeFracturesMap NetworkMeshes::ReturnNodeFracturesMap(){
	// 0. Variables
	NodeFracturesMap node_fract_map;
	// 1. Loop on the fractures (or meshes)
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		// 1.1. Study of the first extremity
		NodeInsertionMap(it->p_ori.index,it->p_tar.index,*it,node_fract_map,it->conductivity);
		// 1.2. Study of the second extremity  (if not defined already)
		NodeInsertionMap(it->p_tar.index,it->p_ori.index,*it,node_fract_map,it->conductivity);
	}
	return node_fract_map;
}

void NetworkMeshes::TranslateY(double trans_value,double y_min,double y_max){
	FractureMesh fract_mesh;
	FluxPoint2D p_origin,p_target;
	double value;
	for (size_t i=0;i<meshes.size();i++){
		value=meshes[i].p_ori.p.y()+trans_value;
		if (value>y_max){value-=y_max-y_min;}
		p_origin=FluxPoint2D(meshes[i].p_ori.p.x(),value,meshes[i].p_ori.index);
		value=meshes[i].p_tar.p.y()+trans_value;
		if (value>y_max){value-=y_max-y_min;}
		p_target=FluxPoint2D(meshes[i].p_tar.p.x(),value,meshes[i].p_tar.index);
		//meshes[i]=FractureMesh(p_origin,p_target,meshes[i].velocity,meshes[i].aperture,meshes[i].mesh_index,meshes[i].neigh_meshes);
		meshes[i].p_ori=p_origin;
		meshes[i].p_tar=p_target;
	}
}

void NetworkMeshes::TranslateX(double trans_value,double x_min,double x_max){
	FractureMesh fract_mesh;
	FluxPoint2D p_origin,p_target;
	double value;
	for (size_t i=0;i<meshes.size();i++){
		value=meshes[i].p_ori.p.x()+trans_value;
		if (value>x_max){value-=x_max-x_min;}
		p_origin=FluxPoint2D(value,meshes[i].p_ori.p.y(),meshes[i].p_ori.index);
		value=meshes[i].p_tar.p.x()+trans_value;
		if (value>x_max){value-=x_max-x_min;}
		p_target=FluxPoint2D(value,meshes[i].p_tar.p.y(),meshes[i].p_tar.index);
		//meshes[i]=FractureMesh(p_origin,p_target,meshes[i].velocity,meshes[i].aperture,meshes[i].mesh_index,meshes[i].neigh_meshes);
		meshes[i].p_ori=p_origin;
		meshes[i].p_tar=p_target;
	}
}

int NetworkMeshes::ReturnIndex(CgalPoint2D pt,string option){
	for (size_t i=0;i<meshes.size();i++){
		if (Points_Equal(pt,meshes[i].p_ori.p)){return meshes[i].p_ori.index;}
		if (Points_Equal(pt,meshes[i].p_tar.p)){return meshes[i].p_tar.index;}
	}
	if (option!="no_warning"){cout << "WARNING in ReturnIndex (NetworkMeshes.cpp): Position not found" << endl;}
	return -1;
}

CgalPoint2D NetworkMeshes::ReturnNodeCoord(int index){
	for (size_t i=0;i<meshes.size();i++){
		if (meshes[i].p_ori.index==index){return meshes[i].p_ori.p;}
		if (meshes[i].p_tar.index==index){return meshes[i].p_tar.p;}
	}
	return CgalPoint2D(-1,-1);
}

void NetworkMeshes::print_DFN(){
	int cpt_mesh=0;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		cout << "Mesh_index " << it->mesh_index << ":" << endl;
		cout << "Mesh " << cpt_mesh << ":" << endl;
		cout << "Index origin: " << it->p_ori.index << endl;
		print(it->p_ori.p);
		cout << "Index target: " << it->p_tar.index << endl;
		print(it->p_tar.p);
		cout << "Conductivity: " << it->conductivity << endl;
		cout << "Aperture: " << it->aperture << endl;
		cpt_mesh++;
	}
}

void NetworkMeshes::print_DFN_conductivity(){
	int cpt_mesh=0;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		cout << "Mesh " << cpt_mesh << ":" << endl;
		cout << "Conductivity: " << it->conductivity << endl;
		cpt_mesh++;
	}
}

void NetworkMeshes::print_border_map(){
	for (BordersMap::iterator it=border_map.begin();it!=border_map.end();it++){
		cout << it->first << " " << it->second << endl;
	}
}

double NetworkMeshes::ReturnDomainLength(){
	if (domain.domain_size_x()==domain.domain_size_y()){return domain.domain_size_x();}
	cout << "WARNING in ReturnDomainLength (NetworkMeshes.cpp): the domain is not a square" << endl;
	return -1;
}

void NetworkMeshes::EvaluateFlowVelocities(ublas_vector DFN_potential){
	FractureMesh fract_mesh;double velocity;
	for (int i=0;i<meshes.size();i++){
		fract_mesh=meshes[i];
		velocity=meshes[i].ReturnConductance()*(DFN_potential(fract_mesh.p_ori.index)-DFN_potential(fract_mesh.p_tar.index))/fract_mesh.ReturnLength();
		meshes[i].velocity=velocity;
	}
}

void NetworkMeshes::print_velocities(){
	int cpt_mesh=0;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		cout << "Mesh " << cpt_mesh << ":" << endl;
		cout << "Index origin: " << it->p_ori.index << endl;
		print(it->p_ori.p);
		cout << "Index target: " << it->p_tar.index << endl;
		print(it->p_tar.p);
		cout << "Flow velocity: " << it->velocity << endl;
		cpt_mesh++;
	}
}

void NetworkMeshes::print_velocities1(){
	double u1=-999,u2=-999;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		//if (it->p_ori.p.x()<=0.5&&it->p_tar.p.x()<=0.5){
		if (it->aperture==1e-3){
			if (u1==-999){u1=it->velocity;}
			else{
				if (fabs(u1-it->velocity)>EPSILON){cout << "WARNING in print_velocities1: different flow velocities" << endl;}
			}
		}
		else if (it->aperture==5*1e-4){
			if (u2==-999){u2=it->velocity;}
			else{
				if (fabs(u2-it->velocity)>EPSILON){cout << "WARNING in print_velocities1: different flow velocities" << endl;}
			}
		}
		else {cout << "WARNING in print_velocities1: case not implemented" << endl;}
	}
	cout << "u1 =" << u1 << endl;
	cout << "u2 =" << u2 << endl;
}

SourceTermDFN NetworkMeshes::ComputeSourceTermFromFlow(string option,string input_path){
	SourceTermDFN source_term_DFN;

	// source term initialization
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		source_term_DFN[it->p_ori.index]=0;
		source_term_DFN[it->p_tar.index]=0;
	}

	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		source_term_DFN[it->p_ori.index]=source_term_DFN[it->p_ori.index]+it->ReturnQeff()*it->aperture*it->ReturnFlowVelocityNormal(it->p_ori.index);
		source_term_DFN[it->p_tar.index]=source_term_DFN[it->p_tar.index]+it->ReturnQeff()*it->aperture*it->ReturnFlowVelocityNormal(it->p_tar.index);
	}

	return source_term_DFN;
}


// return the list of nodes connected to the domain borders
set<int> NetworkMeshes::return_connected_nodes(){
	set<int> connected_nodes;NodeFracturesMap node_fract_map=ReturnNodeFracturesMap();
	for (BordersMap::iterator it=border_map.begin();it!=border_map.end();it++){
		connected_nodes.insert(it->first);
		add_neigh_nodes(connected_nodes,node_fract_map,it->first);
	}
	return connected_nodes;
}

// return a new networkmeshes from a list of nodes
NetworkMeshes NetworkMeshes::return_network_from_nodes(set<int> connected_nodes){
	NetworkMeshes new_net_mesh;
	// Domain
	new_net_mesh.domain=domain;
	// Connected node numbering
	map<int,int> node_numbering;//<new_index,old_index>
	int cpt_node=-1;

	for (set<int>::iterator it1=connected_nodes.begin();it1!=connected_nodes.end();it1++){
		cpt_node++;
		node_numbering[cpt_node]=*it1;
	}
	// nodes and mesh selection
	vector<FractureMesh> mesh_list;FractureMesh mesh;int old_index,new_index;
	int cpt_mesh=0;map<int,int>::iterator it_map;
	for (map<int,int>::iterator it1=node_numbering.begin();it1!=node_numbering.end();it1++){
		new_index=it1->first;old_index=it1->second;
		// Border map
		if (border_map.find(old_index)!=border_map.end()){new_net_mesh.border_map[new_index]=border_map[old_index];}
		// Node map
		new_net_mesh.nodes_map[new_index]=nodes_map[old_index];
		// Inter list
		if (inter_list.find(old_index)!=inter_list.end()){new_net_mesh.inter_list.insert(new_index);}
		// Meshes
		mesh_list=return_mesh_from_node_ori(old_index);
		for (vector<FractureMesh>::iterator it2=mesh_list.begin();it2!=mesh_list.end();it2++){
			if (connected_nodes.find(it2->p_ori.index)!=connected_nodes.end()&&connected_nodes.find(it2->p_tar.index)!=connected_nodes.end()){
				mesh=*it2;
				for (map<int,int>::iterator it3=node_numbering.begin();it3!=node_numbering.end();it3++){
					if (it3->second==mesh.p_ori.index){mesh.p_ori.index=it3->first;}
				}
				for (map<int,int>::iterator it3=node_numbering.begin();it3!=node_numbering.end();it3++){
					if (it3->second==mesh.p_tar.index){mesh.p_tar.index=it3->first;}
				}
				mesh.mesh_index=cpt_mesh;
				new_net_mesh.meshes.push_back(mesh);
				cpt_mesh++;
			}
		}
	}

	new_net_mesh.cpt_inter=cpt_node;
	return new_net_mesh;
}

// return the nodes corresponding to meshes with a flow velocity larger than a given threshold
set<int> NetworkMeshes::return_nodes_from_velocity(Parameters param,double velocity_threshold){
	set<int> list_nodes;
	// compute flow velocities
	ComputeFlowVelocities(*this,param,domain);
	// selection of the meshes with a flow velocity larger than the velocity threshold
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (fabs(it->velocity)>velocity_threshold){
			list_nodes.insert(it->p_ori.index);
			list_nodes.insert(it->p_tar.index);
		}
	}
	return list_nodes;
}

NetworkMeshes NetworkMeshes::return_backbone(Parameters param,double velocity_threshold){
	NetworkMeshes new_network_meshes;
	// selection of the network with nodes connected to the borders
	set<int> connected_nodes=return_connected_nodes();
	new_network_meshes=return_network_from_nodes(connected_nodes);
	if (new_network_meshes.meshes.size()==0){return new_network_meshes;}
	// selection of the meshes with flow velocities larger than a given threshold
	set<int> nodes_from_velocity=new_network_meshes.return_nodes_from_velocity(param,velocity_threshold);
	new_network_meshes=new_network_meshes.return_network_from_nodes(nodes_from_velocity);
	return new_network_meshes;
}

bool NetworkMeshes::connected(Parameters param,double velocity_threshold){
	if (this->meshes.size()<=0){return false;}
	ComputeFlowVelocities(*this,param,domain);
	for (BordersMap::iterator it=border_map.begin();it!=border_map.end();it++){
		if (it->second==RIGHT_BORDER&&fabs(ReturnFlowVelocityNormal(it->first))>velocity_threshold){return true;}
	}
	return false;
}

// return the flow velocity normal to the node
double NetworkMeshes::ReturnFlowVelocityNormal(int node_index){
	if (border_map.find(node_index)==border_map.end()){
		cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): the node in argument is not on the domain border" << endl;
		return -1;
	}
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->p_ori.index==node_index){return it->velocity;}
		if (it->p_tar.index==node_index){return -it->velocity;}
	}
	cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): node not found" << endl;
	return -1;
}

double NetworkMeshes::ReturnAperture(int node_index){
	if (border_map.find(node_index)==border_map.end()){
		cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): the node in argument is not on the domain border" << endl;
		return -1;
	}
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->p_ori.index==node_index){return it->aperture;}
		if (it->p_tar.index==node_index){return it->aperture;}
	}
	cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): node not found" << endl;
	return -1;
}

/*double NetworkMeshes::ReturnQeff(std::map<double,double> Qeff_Fractures,int node_index){
	if (border_map.find(node_index)==border_map.end()){
		cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): the node in argument is not on the domain border" << endl;
		return -1;
	}
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->p_ori.index==node_index){return it->ReturnQeff(Qeff_Fractures);}
		if (it->p_tar.index==node_index){return it->ReturnQeff(Qeff_Fractures);}
	}
	cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): node not found" << endl;
	return -1;
}*/
double NetworkMeshes::ReturnQeff(int node_index){
	if (border_map.find(node_index)==border_map.end()){
		cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): the node in argument is not on the domain border" << endl;
		return -1;
	}
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->p_ori.index==node_index){return it->ReturnQeff();}
		if (it->p_tar.index==node_index){return it->ReturnQeff();}
	}
	cout << "WARNING in ReturnFlowVelocity (NetworkMEshes.cpp): node not found" << endl;
	return -1;
}

void NetworkMeshes::ChangeCondFract(double elec_cond_fract){
	for (int i=0;i<meshes.size();i++){
		meshes[i].conductivity=elec_cond_fract;
	}
}

void NetworkMeshes::ChangeApertureFract(double fract_aperture){
	for (int i=0;i<meshes.size();i++){
		meshes[i].aperture=fract_aperture;
	}
}

double NetworkMeshes::ReturnPorosity(){
	double porosity=0;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		porosity+=it->aperture*it->ReturnLength();
	}
	return porosity/(domain.domain_size_x()*domain.domain_size_y());
}

double NetworkMeshes::ReturnNumberNodes(std::string border){
	int cpt=0;
	for (BordersMap::iterator it=border_map.begin();it!=border_map.end();it++){
		if (it->second==border){cpt++;}
	}
	return cpt;
}

pair<double,double> NetworkMeshes::Return_bmin_bmax(){
	if (meshes.empty()){return make_pair<double,double>(-1,-1);}
	double bmin=meshes.begin()->aperture,bmax=meshes.begin()->aperture;
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		if (it->aperture<bmin){bmin=it->aperture;}
		if (it->aperture>bmax){bmax=it->aperture;}
	}
	return make_pair<double,double>(bmin,bmax);
}

/*void add_neigh_nodes_rec(set<int> & connected_nodes,NodeFracturesMap node_fract_map,int node_index){
	for (ElecPropMap::iterator it1=node_fract_map[node_index].begin();it1!=node_fract_map[node_index].end();it1++){
		if (connected_nodes.find(it1->first)==connected_nodes.end()){
			connected_nodes.insert(it1->first);
			add_neigh_nodes_rec(connected_nodes,node_fract_map,it1->first);
		}
	}
}*/

// returns connected_nodes which contains the nodes connected to node_index (neighbors and neighbors of neighbors...)
void add_neigh_nodes(set<int> & connected_nodes,NodeFracturesMap node_fract_map,int node_index){
	set<int> nodes_to_study;nodes_to_study.insert(node_index);
	while (!nodes_to_study.empty()){
		set<int> new_nodes_to_study;
		for (set<int>::iterator it=nodes_to_study.begin();it!=nodes_to_study.end();it++){
			for (ElecPropMap::iterator it1=node_fract_map[*it].begin();it1!=node_fract_map[*it].end();it1++){
				if (connected_nodes.find(it1->first)==connected_nodes.end()){
					connected_nodes.insert(it1->first);
					new_nodes_to_study.insert(it1->first);
				}
			}
		}
		nodes_to_study=new_nodes_to_study;
	}
}

/*****************************/
// Functions for subnetworks //
/*****************************/
int ReturnNbNodes(SubNetworkMap subnetwork_map){
	set<int> node_index;
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
			node_index.insert(it2->p_ori.index);node_index.insert(it2->p_tar.index);
		}
	}
	return node_index.size();
}

// return the map of node index and a list of their corresponding fractures
NodeFracturesMap ReturnNodeFracturesMap(SubNetworkMap subnetwork_map){
	// 0. Variables
	NodeFracturesMap node_fract_map;
	// 1. Loop on the fractures (or meshes)
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
			// 1.1. Study of the first extremity
			NodeInsertionMap(it2->p_ori.index,it2->p_tar.index,*it2,node_fract_map,it2->conductivity);
			// 1.2. Study of the second extremity  (if not defined already)
			NodeInsertionMap(it2->p_tar.index,it2->p_ori.index,*it2,node_fract_map,it2->conductivity);
		}
	}
	return node_fract_map;
}

int ReturnBlockIndex(SubNetworkMap subnetwork_map,int fract_node_index){
	for (SubNetworkMap::iterator it1=subnetwork_map.begin();it1!=subnetwork_map.end();it1++){
		for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
			if (it2->p_ori.index==fract_node_index||it2->p_tar.index==fract_node_index){
				return it1->first;
			}
		}
	}
	cout << "WARNING in ReturnBlockIndex (NetworkMeshes.cpp): matrix block not found" << endl;
	return -1;
}

/************************/
// Additional functions //
/************************/
// addition of the node in the numbering map
void NodeInsertionMap(int node1,int node2,FractureMesh fract_mesh,NodeFracturesMap& node_fract_map,double cond_fract){
	ElecPropMap prop_map;
	// if already defined
	NodeFracturesMap::iterator it1=node_fract_map.find(node1);
	if (it1!=node_fract_map.end()){prop_map=it1->second;}
	// addition of the studied segment information in the submap
	prop_map[node2]=ElectricProperties(fract_mesh,cond_fract);
	// addition of the information in the main map
	node_fract_map[node1]=prop_map;
}
