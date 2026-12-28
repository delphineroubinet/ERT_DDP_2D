/*
 * DDPDFNFunctions.cpp
 *
 *  Created on: May 27, 2013
 *      Author: delphineroubinet
 */

#include "DDPDFNFunctions.h"
#include "../Utilitaries/Constantes.h"


using namespace std;


// Redefine the fracture network with its intersection with the grid
void FracturesIntersectionGrid(int Nx,int Ny,NetworkMeshes& net_mesh){
	// 1. Variables
	double i_min=net_mesh.domain.min_pt.i,j_min=net_mesh.domain.min_pt.j,
			i_max=net_mesh.domain.max_pt.i,j_max=net_mesh.domain.max_pt.j;
	double delta_x=net_mesh.domain.ReturnDeltaX(Nx),delta_y=net_mesh.domain.ReturnDeltaY(Ny);
	// 2. Grid lines definition
	vector<Segment2D> grid_lines;
	// 2.1. Horizontal lines
	for (int j=1;j<Ny;j++){grid_lines.push_back(Segment2D(CgalPoint2D(i_min,j_min+j*delta_y),CgalPoint2D(i_max,j_min+j*delta_y)));}
	// 2.2. Vertical lines
	for (int i=1;i<Nx;i++){grid_lines.push_back(Segment2D(CgalPoint2D(i_min+i*delta_x,j_min),CgalPoint2D(i_min+i*delta_x,j_max)));}
	// 3. Look for intersection for each fracture
	CgalPoint2D inter;int cpt_node=net_mesh.cpt_inter;bool intersection=true;
	FractureMesh current_fract,fract1,fract2;Segment2D seg_fract;CGAL::Object result;FluxPoint2D inter_node;vector<Segment2D>::iterator it2;
	vector<FractureMesh>::iterator it1;
	int syst_size;
	while(intersection){
		syst_size=net_mesh.meshes.size();
		for (size_t i=0;i<syst_size;i++){
			current_fract=net_mesh.meshes[i];
			seg_fract=Segment2D(current_fract.p_ori.p,current_fract.p_tar.p);intersection=true;
			for (it2=grid_lines.begin();it2!=grid_lines.end();it2++){
				intersection=false;
				result=CGAL::intersection(seg_fract,*it2);
				// if there is intersection -> the studied fracture is divided in 2 fractures
				if (CGAL::assign(inter,result)){
					inter_node=FluxPoint2D(inter,cpt_node+1);
					fract1=FractureMesh(current_fract.p_ori,inter_node,current_fract.aperture,current_fract.conductivity,net_mesh.meshes[i].mesh_index);
					fract2=FractureMesh(inter_node,current_fract.p_tar,current_fract.aperture,current_fract.conductivity,net_mesh.meshes.size());
					if (fract1.ReturnLength()>EPSILON&&fract2.ReturnLength()>EPSILON){
						intersection=true;
						net_mesh.meshes[i]=fract1;net_mesh.meshes.push_back(fract2);
						cpt_node++;
						break;
					}
				}
			}
			if (intersection){break;}
		}
	}
	net_mesh.cpt_inter=cpt_node;
}

SubNetworkMap DefineSubNetwork(DomainMap sub_domains,NetworkMeshes net_mesh){
	SubNetworkMap subnetwork;bool in_domain;
	// 1. Subnetwork initialization
	for (DomainMap::iterator it=sub_domains.begin();it!=sub_domains.end();it++){
		subnetwork[it->first].domain=it->second;
	}
	// 2. Check if each fracture is in each domain
	for (vector<FractureMesh>::iterator it1=net_mesh.meshes.begin();it1!=net_mesh.meshes.end();it1++){
		in_domain=false;
		for (DomainMap::iterator it2=sub_domains.begin();it2!=sub_domains.end();it2++){

			//cout << "(" << it2->second.min_pt.i << "," << it2->second.min_pt.j << ")->(" << it2->second.max_pt.i << "," << it2->second.max_pt.j << ")" << "     ";

			if (it2->second.IsInDomain(it1->ReturnSegment())){
				subnetwork[it2->first].meshes.push_back(*it1);
				if (subnetwork[it2->first].inter_list.find(it1->p_ori.index)==subnetwork[it2->first].inter_list.end()){
					subnetwork[it2->first].cpt_inter++;
				}
				if (subnetwork[it2->first].inter_list.find(it1->p_tar.index)==subnetwork[it2->first].inter_list.end()){
					subnetwork[it2->first].cpt_inter++;
				}
				in_domain=true;
				// check if the segment intersects the domain borders
				string border=it2->second.ReturnBorder(it1->p_ori.p);
				if (border!=NO_BORDER){subnetwork[it2->first].border_map[it1->p_ori.index]=border;}
				border=it2->second.ReturnBorder(it1->p_tar.p);
				if (border!=NO_BORDER){subnetwork[it2->first].border_map[it1->p_tar.index]=border;}
				break;
			}
		}
		if (!in_domain){
			cout << "WARNING in DefineSubNetwork (DDPDFNFunctions.cpp): fracture not inside a subdomain" << endl;
			print(it1->p_ori.p);print(it1->p_tar.p);
			exit(0);
		}
	}
	return subnetwork;
}

// Define the DFN for the DDP configuration (addition of subfractures corresponding to fractures included in matrix blocks)
SubNetworkMap DDPNetworkMeshes(NetworkMeshes& net_mesh,int Nx,int Ny){
	// 1. Variables
	// 2. Definition of the new fracture network considering intersections with grid lines
	if ((Nx!=1||Ny!=1)&&net_mesh.meshes.size()>0){
		FracturesIntersectionGrid(Nx,Ny,net_mesh);
	}
	// 3. Blocks definition
	DomainMap sub_domains=DefineSubDomains(net_mesh.domain,Nx,Ny);
	// 4. Determination of fractures inside each matrix block
	return DefineSubNetwork(sub_domains,net_mesh);
}

void ReturnCoeffHydro(double Gamma,double L,double y1,double y2,double ym,double& coeff1,double& coeff2){
	double gamma_L=exp(-sqrt(Gamma)*L)-exp(sqrt(Gamma)*L);
	coeff2=(y2-ym-(y1-ym)*exp(sqrt(Gamma)*L))/gamma_L;
	coeff1=y1-coeff2-ym;
}

// Return the linear system coefficients to express the derivative at a fracture node taking into account exchange with the matrix
void ReturnDerivativeCoeffFull(double x,double L,double k,double& a1,double& a2,double& a3){
	// 1. Variables
	double k_=sqrt(k),delta=exp(k_*x)+exp(-k_*x),
	gamma=exp(-k_*L)-exp(k_*L);
	// 2. Coefficient computation
	a1=k_*exp(k_*x)+k_*delta*exp(k_*L)/gamma;
	a2=-k_*delta/gamma;
	a3=-k_*exp(k_*x)+k_*delta*(1-exp(k_*L))/gamma;

	if (a1>1e10){cout << "k_ = " << k_ << ", delta = " << delta << ", gamma = " << gamma << endl;}
	if (a1>1e10){cout << "x = " << x << ", L = " << L << endl;}
}

// return the cumulated potential value along a fracture taking into account interaction with the porous domain
void CumulatePotFractCoeff(double L,double k,double& coeff1,double& coeff2,double& coeff3){
	double k_=sqrt(k),gammaL=exp(-k_*L)-exp(k_*L);
	coeff1=(exp(k_*L)-1)/k_+exp(k_*L)*(exp(-k_*L)+exp(k_*L)-2)/(gammaL*k_);
	coeff2=-(exp(-k_*L)+exp(k_*L)-2)/(gammaL*k_);
	coeff3=L-coeff1-coeff2;
}


///////////////////////////// FUNCTIONS FOR SP STUDY /////////////////////////////////
double function_f12_star(double x,double gamma1,double Gamma1,double Gamma2,double C1_hydro,double C2_hydro){
	return gamma1*(C1_hydro*exp(sqrt(Gamma1)*x)+C2_hydro*exp(-sqrt(Gamma1)*x))/(Gamma1-Gamma2);
}

double der_function_f12_star(double x,double gamma1,double Gamma1,double Gamma2,double C1_hydro,double C2_hydro){
	return gamma1*(sqrt(Gamma1)*C1_hydro*exp(sqrt(Gamma1)*x)-sqrt(Gamma1)*C2_hydro*exp(-sqrt(Gamma1)*x))/(Gamma1-Gamma2);
}

// Return the linear system coefficients to express the derivative at a fracture node taking into account exchange with the matrix with SP
void ReturnDerivativeCoeffSP(double x,double L,double Gamma2,double Gamma1,double gamma1,double C1_hydro,double C2_hydro,double& a1,double& a2,double& a3,double& a4){
	// 1. Variables
	double phi1=exp(sqrt(Gamma2)*x),phi2=exp(-sqrt(Gamma2)*x),g1=exp(-sqrt(Gamma2)*L)-exp(sqrt(Gamma2)*L);
	double f12_0_star=function_f12_star(0,gamma1,Gamma1,Gamma2,C1_hydro,C2_hydro),f12_L_star=function_f12_star(L,gamma1,Gamma1,Gamma2,C1_hydro,C2_hydro);
	double der_G2=der_function_f12_star(x,gamma1,Gamma1,Gamma2,C1_hydro,C2_hydro);
	// 2. Coefficient computation
	a1=sqrt(Gamma2)*phi1+sqrt(Gamma2)*exp(sqrt(Gamma2)*L)*(phi1+phi2)/g1;
	a2=-sqrt(Gamma2)*(phi1+phi2)/g1;
	a3=sqrt(Gamma2)*((phi1+phi2)*(1-exp(sqrt(Gamma2)*L))/g1-phi1);
	a4=f12_L_star*sqrt(Gamma2)*(phi1+phi2)/g1-f12_0_star*sqrt(Gamma2)*exp(sqrt(Gamma2)*L)*(phi1+phi2)/g1-f12_0_star*sqrt(Gamma2)*phi1+der_G2;
}

// return the cumulated potential value along a fracture taking into account interaction with the porous domain with SP
void CumulativeFractCoeffSP(double L,double Gamma2,double Gamma1,double gamma1,double C1_hydro,double C2_hydro,double& coeff1,double& coeff2,double& coeff3,double& coeff4){
	double g1=exp(-sqrt(Gamma2)*L)-exp(sqrt(Gamma2)*L),g2=((exp(sqrt(Gamma2)*L)-1)+(exp(-sqrt(Gamma2)*L)-1))/sqrt(Gamma2);
	double f12_0_star=function_f12_star(0,gamma1,Gamma1,Gamma2,C1_hydro,C2_hydro),f12_L_star=function_f12_star(L,gamma1,Gamma1,Gamma2,C1_hydro,C2_hydro);
	coeff1=(exp(sqrt(Gamma2)*L)-1)/sqrt(Gamma2)+g2*exp(sqrt(Gamma2)*L)/g1;
	coeff2=-g2/g1;
	coeff3=(1-exp(sqrt(Gamma2)*L))*(g2/g1+1/sqrt(Gamma2))+L;
	coeff4=-g2/g1*f12_0_star*exp(sqrt(Gamma2)*L)
			+g2/g1*f12_L_star-f12_0_star*(exp(sqrt(Gamma2)*L)-1)/sqrt(Gamma2)
			+gamma1*C1_hydro*(exp(sqrt(Gamma1)*L)-1)/(sqrt(Gamma1)*(Gamma1-Gamma2))
			-gamma1*C2_hydro*(exp(-sqrt(Gamma1)*L)-1)/(sqrt(Gamma1)*(Gamma1-Gamma2));
}
