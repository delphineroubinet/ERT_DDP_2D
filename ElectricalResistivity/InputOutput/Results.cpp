/*
 * Results.cpp
 *
 *  Created on: Jun 29, 2012
 *      Author: delphine
 */


#include "Results.h"
#include "../Utilitaries/Storage/Structures.h"
#include <fstream>
#include <iostream>
#include <math.h>

using namespace std;


////////////////////////////////
// Results for DFN Generation //
////////////////////////////////
Results::Results(string output_file_,NetworkMeshes net_meshes_){
	output_file=output_file_;net_meshes=net_meshes_;
	WriteDFNDefinition();
}

void Results::WriteDFNDefinition(){
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	vector<FractureMesh> meshes=net_meshes.meshes;
	//output.precision(30);
	for (vector<FractureMesh>::iterator it=meshes.begin();it!=meshes.end();it++){
		/*CgalPoint2D center=it->ReturnCenter();
		output << center.x() << " " << center.y() << " " << it->ReturnAngle() << " " << it->aperture << " " << it->ReturnLength() << endl;*/
		output << it->p_ori.p.x() << " " << it->p_ori.p.y() << " " << it->p_tar.p.x() << " " << it->p_tar.p.y() << endl;
	}
	output.close();
}

/*Results::Results(string output_file_,NetworkMeshes net_meshes_,ublas_vector res_){
	if (!net_meshes_.meshes.empty()){
		output_file=output_file_;net_meshes=net_meshes_;res2=res_;
		std::ofstream output(output_file.c_str(), std::ofstream::out);
		vector<FractureMesh>::iterator it;
		for (it=net_meshes.meshes.begin();it!=net_meshes.meshes.end();it++){
			output << it->p_ori.p.x() << " " << it->p_ori.p.y() << " " << res2(it->p_ori.index) << " " << it->velocity << endl;
		}
		it--;
		output << it->p_tar.p.x() << " " << it->p_tar.p.y() << " " << res2(it->p_tar.index) << " " << -it->velocity << endl;
		cout << it->p_tar.p.x() << endl;
		output.close();
	}
}*/
Results::Results(string output_file_,NetworkMeshes net_meshes_,ublas_vector res_){
	if (!net_meshes_.meshes.empty()){
		output_file=output_file_;net_meshes=net_meshes_;res2=res_;
		std::ofstream output(output_file.c_str(), std::ofstream::out);
		vector<FractureMesh>::iterator it;
		for (it=net_meshes.meshes.begin();it!=net_meshes.meshes.end();it++){
			output << it->p_ori.p.x() << " " << it->p_ori.p.y() << " " << res2(it->p_ori.index) << endl;
			output << it->p_tar.p.x() << " " << it->p_tar.p.y() << " " << res2(it->p_tar.index) << endl;
		}
		output.close();
	}
}

Results::Results(string output_file_,SubNetworkMap subnetworks,ublas_vector res,double delta_x,int Ny){
	output_file=output_file_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (SubNetworkMap::iterator it1=subnetworks.begin();it1!=subnetworks.end();it1++){
		std::pair<int,int> indices=return_indices(it1->first,Ny);
		if (it1->second.meshes.size()>0){
			double average=0,cum_length=0;int cpt=0;
			for (vector<FractureMesh>::iterator it2=it1->second.meshes.begin();it2!=it1->second.meshes.end();it2++){
				average+=res(it2->p_ori.index)+res(it2->p_tar.index);
				cum_length+=it2->ReturnLength();
				cpt+=2;
			}
			if (cum_length>=delta_x){output << indices.first << " " << indices.second << " " << average/(double)cpt << endl;}
			else{output << indices.first << " " << indices.second << " " << NOT_DEFINED << endl;}
		}
		else{output << indices.first << " " << indices.second << " " << NOT_DEFINED << endl;}
	}
	output.close();
}

Results::Results(string output_file_,map<double,double> map_perm_){
	output_file=output_file_;map_perm=map_perm_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (map<double,double>::iterator it=map_perm.begin();it!=map_perm.end();it++){
		output << it->first << " " << it->second << endl;
	}
	output.close();
}

Results::Results(string output_file_,vector<double> res1,vector<double> res2){
	output_file=output_file_;
	if (res1.size()!=res2.size()){
		cout << "WARNING IN  Results (Results.cpp): vector sizes are different" << endl;
	}
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (int i=0;i<res1.size();i++){
		output << res1[i] << " " << res2[i] << endl;
	}
	output.close();
}

Results::Results(string output_file_,map<pair<double,double>,double> map_perm_){
	output_file=output_file_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (map<pair<double,double>,double>::iterator it=map_perm_.begin();it!=map_perm_.end();it++){
		output << it->first.first << " " << it->first.second << " " << it->second << endl;
	}
	output.close();
}


Results::Results(string output_file_,double value,map<double,double> map_perm_){
	output_file=output_file_;map_perm=map_perm_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	output.precision(10);
	output << value << " " << 0 << endl;
	for (map<double,double>::iterator it=map_perm.begin();it!=map_perm.end();it++){
		output << it->first << " " << it->second << endl;
	}
	output.close();
}

Results::Results(string output_file_,map<int,double> map_res1_){
	output_file=output_file_;map_res1=map_res1_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	//output.precision(10);
	for (map<int,double>::iterator it=map_res1.begin();it!=map_res1.end();it++){
		output << it->first << " " << it->second << endl;
	}
	output.close();
}

Results::Results(string output_file_,ublas_matrix res1_){
	output_file=output_file_;res1=res1_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	//output.precision(12);
	for (int i=0;i<res1.size1();i++){
		for (int j=0;j<res1.size2();j++){
			output << i << " " << j << " " << res1(i,j) << endl;
		}
	}
	output.close();
}

Results::Results(string output_file_,ublas_vector res2_){
	output_file=output_file_;res2=res2_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (int i=0;i<res2.size();i++){
		output << res2(i) << endl;
	}
	output.close();
}

Results::Results(string output_file_,string output_file1_,map<int,double> map_res1_,map<int,double> map_res2_,map<int,double> map_res3_){
	output_file=output_file_;map_res1=map_res1_;
	output_file1=output_file1_;map_res2=map_res2_;
	map_res3=map_res3_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	//output.precision(10);
	for (map<int,double>::iterator it=map_res1.begin();it!=map_res1.end();it++){
		output << map_res3[it->first] << " " << it->second << endl;
	}
	output.close();
	std::ofstream output1(output_file1.c_str(), std::ofstream::out);
	//output.precision(10);
	for (map<int,double>::iterator it=map_res2.begin();it!=map_res2.end();it++){
		output1 << map_res3[it->first] << " " << it->second << endl;
	}
	output1.close();
}

void Results::post_processing(string output_file_,map<int,double> map_values){
	int N=30;
	double min_value=get_min_value(map_values);
	double max_value=get_max_value(map_values);
	vector<double> length_scale=define_scale(min_value,max_value,N,0);
	std::map<int,double> pdf_values;std::map<double,double> pdf_values_final;
	// cumulative distribution computation  with change Jan 2016
	double current_value,current_value_next; int nb_part_pdf;
	for (int i=0;i<N-1;i++){
		current_value=length_scale[i];
		current_value_next=length_scale[i+1];
		nb_part_pdf = 0;
		for (map<int,double>::iterator it=map_values.begin();it!=map_values.end();it++){
			if (current_value<=it->second&&it->second<current_value_next) {nb_part_pdf++;}
			if (it->second==current_value_next&&current_value_next==max_value){nb_part_pdf++;}
		}
		pdf_values[i] = nb_part_pdf;
	}
	for (int i=0;i<N-1;i++){
		pdf_values_final[0.5*(length_scale[i]+length_scale[i+1])]=pdf_values[i]/(map_values.size()*(length_scale[i+1]-length_scale[i]));
	}

	output_file=output_file_;
	std::ofstream output(output_file.c_str(), std::ofstream::out);
	for (map<double,double>::iterator it=pdf_values_final.begin();it!=pdf_values_final.end();it++){
		output << it->first << " " << it->second << endl;
	}
	output.close();
}
