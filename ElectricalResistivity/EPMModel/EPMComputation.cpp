/*
 * EPMComputation.cpp
 *
 *  Created on: Apr 25, 2013
 *      Author: delphineroubinet
 */

#include "EPMComputation.h"
#include "../Utilitaries/Constantes.h"
#include "../Utilitaries/Math/Operations.h"
#include "../DFNModel/NetworkMeshes.h"


using namespace std;


double ReturnFVMFactor(string border,double delta_x,double delta_y){
	if (border==LEFT_BORDER||border==RIGHT_BORDER){return delta_y/delta_x;}
	else if (border==BOTTOM_BORDER||border==TOP_BORDER){return delta_x/delta_y;}
	else{cout << "WARNING in ReturnFVMFactor (EPMComputation.cpp): border not defined" << endl;}
	return -1;
}

double ReturnFVMRegularCoeff(string border,double current_cond,double neigh_cond,double delta_x,double delta_y){
	double value=ReturnFVMFactor(border,delta_x,delta_y);
	return Harmonic_Mean(current_cond,neigh_cond)*value;
}

void BoundCondCoeffs(string border,BoundaryConditions bound_cond,double current_cond,double delta_x,double delta_y,double& coeff1,double& coeff2,double& coeff3){
	coeff1=0,coeff2=0,coeff3=0;
	if (bound_cond.bc_type==DIRICHLET){
		double value=2*ReturnFVMFactor(border,delta_x,delta_y);
		coeff1=current_cond*value;
		coeff3=coeff1*bound_cond.bc_value;
	}
	else if (bound_cond.bc_type==NEUMANN){
		coeff3=bound_cond.bc_value;
	}
	else if (bound_cond.bc_type==MIXED_BC){	// in this case, bc_value is the distance from the source term to the studied boundary cell
		coeff1=current_cond*bound_cond.bc_value;
		if (border==LEFT_BORDER||border==RIGHT_BORDER){coeff1=coeff1*delta_y;}
		else if (border==BOTTOM_BORDER||border==TOP_BORDER){coeff1=coeff1*delta_x;}
		else{cout << "WARNING in BoundCondCoeffs (EPMComputation.cpp): border not defined" << endl;}
	}
	else{
		cout << "WARNING in BoundCondCoeffs (EPMDComputation.cpp): boundary condition not implemented" << endl;
		cout << bound_cond.bc_type << endl;
	}
}

void CoefficientsLinearSystem(int i,int j,int Nx,int Ny,string border,BoundaryConditionsEPM bc_def_epm,ublas_matrix porous_cond,double delta_x,double delta_y,double& coeff1,double& coeff2,double& coeff3,int& index_neigh){
	coeff1=0,coeff2=0,coeff3=0;
	map<std::string,BoundaryConditions> bc_cell=bc_def_epm[make_pair(i,j)];
	// 1. Neighbor and coefficients definition
	if (border==LEFT_BORDER){
		if (i==0){BoundCondCoeffs(border,bc_cell[LEFT_BORDER],porous_cond(i,j),delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond(i,j),porous_cond(i-1,j),delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i-1,j,Ny);
		}
	}
	else if (border==RIGHT_BORDER){
		if (i==Nx-1){BoundCondCoeffs(border,bc_cell[RIGHT_BORDER],porous_cond(i,j),delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond(i,j),porous_cond(i+1,j),delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i+1,j,Ny);
		}
	}
	else if (border==BOTTOM_BORDER){
		if (j==0){BoundCondCoeffs(border,bc_cell[BOTTOM_BORDER],porous_cond(i,j),delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond(i,j),porous_cond(i,j-1),delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i,j-1,Ny);
		}
	}
	else if (border==TOP_BORDER){
		if (j==Ny-1){BoundCondCoeffs(border,bc_cell[TOP_BORDER],porous_cond(i,j),delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond(i,j),porous_cond(i,j+1),delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i,j+1,Ny);
		}
	}
	else{cout << "WARNING in CoefficientsLinearSystem (EPMComputation.cpp): border not defined" << endl;}
}

void CoefficientsLinearSystem2(int i,int j,int Nx,int Ny,string border,BoundaryConditionsEPM bc_def_epm,double** porous_cond,double delta_x,double delta_y,double& coeff1,double& coeff2,double& coeff3,int& index_neigh){
	coeff1=0,coeff2=0,coeff3=0;
	map<std::string,BoundaryConditions> bc_cell=bc_def_epm[make_pair(i,j)];
	// 1. Neighbor and coefficients definition
	if (border==LEFT_BORDER){
		if (i==0){BoundCondCoeffs(border,bc_cell[LEFT_BORDER],porous_cond[i][j],delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond[i][j],porous_cond[i-1][j],delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i-1,j,Ny);
		}
	}
	else if (border==RIGHT_BORDER){
		if (i==Nx-1){BoundCondCoeffs(border,bc_cell[RIGHT_BORDER],porous_cond[i][j],delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond[i][j],porous_cond[i+1][j],delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i+1,j,Ny);
		}
	}
	else if (border==BOTTOM_BORDER){
		if (j==0){BoundCondCoeffs(border,bc_cell[BOTTOM_BORDER],porous_cond[i][j],delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond[i][j],porous_cond[i][j-1],delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i,j-1,Ny);
		}
	}
	else if (border==TOP_BORDER){
		if (j==Ny-1){BoundCondCoeffs(border,bc_cell[TOP_BORDER],porous_cond[i][j],delta_x,delta_y,coeff1,coeff2,coeff3);}
		else{
			coeff1=ReturnFVMRegularCoeff(border,porous_cond[i][j],porous_cond[i][j+1],delta_x,delta_y);
			coeff2=-coeff1;
			index_neigh=return_index(i,j+1,Ny);
		}
	}
	else{cout << "WARNING in CoefficientsLinearSystem (EPMComputation.cpp): border not defined" << endl;}
}

// Return the boundary condition value for mixed conditions = n.r/r^2
// where n is the outward normal of the studied border and r the vector from the point source to the considered border position
double ReturnMixedBoundCondValue(SourceTermsDef source_terms,int i_cell,int j_cell,int Nx,int Ny,Domain domain,string border){
	// 0. Parameters
	double delta_x=domain.ReturnDeltaX(Nx),delta_y=domain.ReturnDeltaY(Ny);

	// 1. Determine for the source and studied cell location
	// source term position
	if (source_terms.size()!=1){cout << "WARNING in ReturnMixedBoundCondValue (EPMComputation.cpp): case not implemented" << endl;return -1;}
	double x_source=source_terms.begin()->x_position,y_source=source_terms.begin()->y_position;

	CGAL::Point_2<K_CGAL> pt_source(x_source,y_source);
	// studied cell position
	CgalPoint2D cell_center=CenterPosition(make_pair(i_cell,j_cell),make_pair(delta_x,delta_y));
	double x_cell=cell_center.x(),y_cell=cell_center.y();
	// 2. Vectors definition
	// Unit vector definition and correction of the cell position (from the center of the cell to the border)
	double x_normal,y_normal;
	if (border==LEFT_BORDER){
		x_cell-=0.5*delta_x;
		x_normal=-1;y_normal=0;
	}
	else if (border==RIGHT_BORDER){
		x_cell+=0.5*delta_x;
		x_normal=1;y_normal=0;
	}
	else if (border==BOTTOM_BORDER){
		y_cell-=0.5*delta_y;
		x_normal=0;y_normal=-1;
	}
	else if (border==TOP_BORDER){cout << "WARNING in ReturnMixedBoundCondValue (EPMComputation.cpp): case not implemented" << endl;return -1;}
	CGAL::Point_2<K_CGAL> pt1_normal(x_cell,y_cell),pt2_normal(x_cell+x_normal,y_cell+y_normal);
	CGAL::Vector_2<K_CGAL> normal_vect(pt1_normal,pt2_normal);
	// Vector from the source to the studied position
	CGAL::Vector_2<K_CGAL> source_vect(pt_source,pt1_normal);
	// 3. Computation of the scalar product
	double scalar_product=source_vect*normal_vect;
	// 4. Return n.r/r^2
	return scalar_product/source_vect.squared_length();
}

// Return the boundary conditions
BoundaryConditions ReturnBoundaryConditions(Domain domain,string border,int i,int j,int Nx,int Ny,BoundaryConditionsDef bc_map,SourceTermsDef source_terms){
	// regular Dirichlet and Neumann conditions
	if (bc_map[border].bc_type==DIRICHLET||bc_map[border].bc_type==NEUMANN){
		return bc_map[border];
	}
	// gradient conditions
	else if (bc_map[border].bc_type==DIR_GRADIENT){
		string border1,border2;
		ReturnOppositeBorders(border,border1,border2);
		if (bc_map[border1].bc_type!=DIRICHLET||bc_map[border2].bc_type!=DIRICHLET){
			cout << "WARNING in ReturnBoundaryConditions (EPMComputation.cpp): option not defined" << endl;
		}
		// for the position k along the border "border" composed of Nk cells
		int k,Nk;
		if (border==LEFT_BORDER||border==RIGHT_BORDER){k=j;Nk=Ny;}
		if (border==TOP_BORDER||border==BOTTOM_BORDER){k=i;Nk=Nx;}
		double bc_value=(bc_map[border2].bc_value-bc_map[border1].bc_value)*(k+0.5)/(double)Nk+bc_map[border1].bc_value;
		return BoundaryConditions(DIRICHLET,bc_value);
	}
	else if (bc_map[border].bc_type==MIXED_BC){
		double bc_value=ReturnMixedBoundCondValue(source_terms,i,j,Nx,Ny,domain,border);
		return BoundaryConditions(MIXED_BC,bc_value);
	}
	else{cout << "WARNING in ReturnBoundaryConditions (EPMComputation.cpp): boundary conditions not defined" << endl;}
	return BoundaryConditions();
}

// define boundary conditions for the EPM model
BoundaryConditionsEPM BoundaryConditionsDefinition(Domain domain,int Nx,int Ny,BoundaryConditionsDef bc_map,SourceTermsDef source_terms,SourceTermsEPM& source_terms_epm){
	BoundaryConditionsEPM bc_def_epm;
	// Left and right borders
	for (int j=0;j<Ny;j++){
		// Left border
		bc_def_epm[make_pair(0,j)].insert(make_pair(LEFT_BORDER,ReturnBoundaryConditions(domain,LEFT_BORDER,0,j,Nx,Ny,bc_map,source_terms)));
		// Right border
		bc_def_epm[make_pair(Nx-1,j)].insert(make_pair(RIGHT_BORDER,ReturnBoundaryConditions(domain,RIGHT_BORDER,Nx-1,j,Nx,Ny,bc_map,source_terms)));
	}
	// Top and bottom borders
	for (int i=0;i<Nx;i++){
		// Bottom border
		bc_def_epm[make_pair(i,0)].insert(make_pair(BOTTOM_BORDER,ReturnBoundaryConditions(domain,BOTTOM_BORDER,i,0,Nx,Ny,bc_map,source_terms)));
		// Top border
		bc_def_epm[make_pair(i,Ny-1)].insert(make_pair(TOP_BORDER,ReturnBoundaryConditions(domain,TOP_BORDER,i,Ny-1,Nx,Ny,bc_map,source_terms)));
	}
	// Source terms
	for (SourceTermsDef::iterator it1=source_terms.begin();it1!=source_terms.end();it1++){
		pair<int,int> indices=return_indices(it1->x_position,it1->y_position,domain.ReturnDeltaX(Nx),domain.ReturnDeltaY(Ny));
		source_terms_epm[indices]=it1->source_value;
	}
	return bc_def_epm;
}

BoundaryConditionsEPM BoundaryConditionsDefinitionTestCond(Domain domain,int Nx,int Ny,BoundaryConditionsDef bc_map,SourceTermsDef source_terms,SourceTermsEPM& source_terms_epm, ublas_matrix porous_cond){
	BoundaryConditionsEPM bc_def_epm;
	// Left and right borders
	for (int j=0;j<Ny;j++){
		// Left border
		bc_def_epm[make_pair(0,j)].insert(make_pair(LEFT_BORDER,ReturnBoundaryConditions(domain,LEFT_BORDER,0,j,Nx,Ny,bc_map,source_terms)));
		// Right border
		bc_def_epm[make_pair(Nx-1,j)].insert(make_pair(RIGHT_BORDER,ReturnBoundaryConditions(domain,RIGHT_BORDER,Nx-1,j,Nx,Ny,bc_map,source_terms)));
	}
	// Top and bottom borders
	for (int i=0;i<Nx;i++){
		// Bottom border
		bc_def_epm[make_pair(i,0)].insert(make_pair(BOTTOM_BORDER,ReturnBoundaryConditions(domain,BOTTOM_BORDER,i,0,Nx,Ny,bc_map,source_terms)));
		// Top border
		bc_def_epm[make_pair(i,Ny-1)].insert(make_pair(TOP_BORDER,ReturnBoundaryConditions(domain,TOP_BORDER,i,Ny-1,Nx,Ny,bc_map,source_terms)));
	}
	// Source terms
	for (SourceTermsDef::iterator it1=source_terms.begin();it1!=source_terms.end();it1++){
		pair<int,int> indices=return_indices(it1->x_position,it1->y_position,domain.ReturnDeltaX(Nx),domain.ReturnDeltaY(Ny));
		// Test the position of the source term (make sure that it is inside a defined cell to fix the problems related to source term at the top or bottom of the domain
		// case out of the domain
		if (indices.second>=Ny){indices.second=indices.second-1;}
		if (porous_cond(indices.first,indices.second)==EPSILON_COND){
			// if the electrode is located at the bottom of the domain
			if (porous_cond(indices.first,indices.second+1)!=EPSILON_COND){
				indices.second=indices.second+1;
			}
			// if the electrode is located at the top of the domain
			else if (porous_cond(indices.first,indices.second-1)!=EPSILON_COND){
				indices.second=indices.second-1;
			}
		}
		if (porous_cond(indices.first,indices.second)==EPSILON_COND){
			cout << "WARNING in BoundaryConditionsDefinitionTestCond (EPMComputation.cpp): electrode is out of the domain" << endl;
		}
		source_terms_epm[indices]=it1->source_value;
	}
	return bc_def_epm;
}

BoundaryConditionsEPM BoundaryConditionsDefinitionTestCond2(Domain domain,int Nx,int Ny,BoundaryConditionsDef bc_map,SourceTermsDef source_terms,SourceTermsEPM& source_terms_epm, double** porous_cond){
	BoundaryConditionsEPM bc_def_epm;
	// Left and right borders
	for (int j=0;j<Ny;j++){
		// Left border
		bc_def_epm[make_pair(0,j)].insert(make_pair(LEFT_BORDER,ReturnBoundaryConditions(domain,LEFT_BORDER,0,j,Nx,Ny,bc_map,source_terms)));
		// Right border
		bc_def_epm[make_pair(Nx-1,j)].insert(make_pair(RIGHT_BORDER,ReturnBoundaryConditions(domain,RIGHT_BORDER,Nx-1,j,Nx,Ny,bc_map,source_terms)));
	}
	// Top and bottom borders
	for (int i=0;i<Nx;i++){
		// Bottom border
		bc_def_epm[make_pair(i,0)].insert(make_pair(BOTTOM_BORDER,ReturnBoundaryConditions(domain,BOTTOM_BORDER,i,0,Nx,Ny,bc_map,source_terms)));
		// Top border
		bc_def_epm[make_pair(i,Ny-1)].insert(make_pair(TOP_BORDER,ReturnBoundaryConditions(domain,TOP_BORDER,i,Ny-1,Nx,Ny,bc_map,source_terms)));
	}
	// Source terms
	for (SourceTermsDef::iterator it1=source_terms.begin();it1!=source_terms.end();it1++){
		pair<int,int> indices=return_indices(it1->x_position,it1->y_position,domain.ReturnDeltaX(Nx),domain.ReturnDeltaY(Ny));

		// Test the position of the source term (make sure that it is inside a defined cell to fix the problems related to source term at the top or bottom of the domain
		// case out of the domain
		if (indices.second>=Ny){indices.second=indices.second-1;}
		if (porous_cond[indices.first][indices.second]==0){
			// if the electrode is located at the bottom of the domain
			if (porous_cond[indices.first][indices.second+1]!=0){
				indices.second=indices.second+1;
			}
			// if the electrode is located at the top of the domain
			else if (porous_cond[indices.first][indices.second-1]!=0){
				indices.second=indices.second-1;
			}
		}
		source_terms_epm[indices]=it1->source_value;
	}
	return bc_def_epm;
}

// Electric current computation
void ElectricCurrentComputation(Parameters param,ublas_matrix potential,ublas_matrix mat_cond,ublas_matrix & electric_current_x,ublas_matrix & electric_current_y){
	// 1. Parameters
	int Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	double Lx=param.domain_param.Lx,Ly=param.domain_param.Ly;
	double delta_x=param.simu_param.EPM_param.ReturnDeltax(Lx),delta_y=param.simu_param.EPM_param.ReturnDeltay(Ly);
	ublas_matrix elec_current_x(Nx-1,Ny),elec_current_y(Nx,Ny-1);
	for (int i=0;i<Nx-1;i++){
		for (int j=0;j<Ny-1;j++){
			elec_current_x(i,j)=-Harmonic_Mean(mat_cond(i,j),mat_cond(i+1,j))*(potential(i+1,j)-potential(i,j))*delta_y/delta_x;
			elec_current_y(i,j)=-Harmonic_Mean(mat_cond(i,j),mat_cond(i,j+1))*(potential(i,j+1)-potential(i,j))*delta_x/delta_y;
		}
		elec_current_x(i,Ny-1)=-Harmonic_Mean(mat_cond(i,Ny-1),mat_cond(i+1,Ny-1))*(potential(i+1,Ny-1)-potential(i,Ny-1))*delta_y/delta_x;
	}
	for (int j=0;j<Ny-1;j++){
		elec_current_y(Nx-1,j)=-Harmonic_Mean(mat_cond(Nx-1,j),mat_cond(Nx-1,j+1))*(potential(Nx-1,j+1)-potential(Nx-1,j))*delta_x/delta_y;
	}
	electric_current_x=elec_current_x;electric_current_y=elec_current_y;
}

// Electric current average on a face
double TotalElectricCurrentEPM(Parameters param,ublas_matrix potential,ublas_matrix mat_cond,string face){
	double elec_flow=0;int Nx=param.simu_param.EPM_param.Nx,Ny=param.simu_param.EPM_param.Ny;
	ublas_matrix electric_current_x, electric_current_y;
	ElectricCurrentComputation(param,potential,mat_cond,electric_current_x,electric_current_y);
	if (face==BOTTOM_BORDER){
		for (int i=0;i<Nx;i++){
			elec_flow+=-electric_current_y(i,0);
		}
		return elec_flow;
	}
	else if (face==RIGHT_BORDER){
		for (int j=0;j<Ny;j++){
			elec_flow+=electric_current_x(Nx-2,j);
		}
		return elec_flow;
	}
	cout << "WARNING in AverageElectricCurrent (EPMComputation.cpp): case not implemented" << endl;
	return -1;
}

// return equivalent conductivity
double EquivalentConductivityEPM(Parameters param,ublas_matrix potential,ublas_matrix mat_cond){
	if (param.simu_param.bc_map[TOP_BORDER].bc_type==DIRICHLET&&param.simu_param.bc_map[BOTTOM_BORDER].bc_type==DIRICHLET){
		return TotalElectricCurrentEPM(param,potential,mat_cond,BOTTOM_BORDER)/param.domain_param.Lx*param.domain_param.Ly/(param.simu_param.bc_map[TOP_BORDER].bc_value-param.simu_param.bc_map[BOTTOM_BORDER].bc_value);
	}
	cout << "WARNING in AverageElectricCurrent (EPMComputation.cpp): case not implemented" << endl;
	return -1;
}

void FlowVelocityComputationEPM(Parameters param,ublas_matrix hydraulic_head,ublas_matrix mat_cond,BoundaryConditionsEPM bc_def_epm,
		ublas_matrix & flow_velocity_x,ublas_matrix & flow_velocity_y,map<int,double> & flow_velocity_left,map<int,double> & flow_velocity_bottom){
	// 1. Parameters
	int Nx=mat_cond.size1(),Ny=mat_cond.size2();
	double Lx=param.domain_param.Lx,Ly=param.domain_param.Ly;
	double delta_x=Lx/(double)Nx,delta_y=Ly/(double)Ny;
	ublas_matrix current_flow_velocity_x(Nx,Ny),current_flow_velocity_y(Nx,Ny);
	map<string,BoundaryConditions> bc_map;

	for (int i=0;i<Nx-1;i++){
		for (int j=0;j<Ny-1;j++){
			current_flow_velocity_x(i,j)=-Harmonic_Mean(mat_cond(i,j),mat_cond(i+1,j))*(hydraulic_head(i+1,j)-hydraulic_head(i,j))/delta_x;
			current_flow_velocity_y(i,j)=-Harmonic_Mean(mat_cond(i,j),mat_cond(i,j+1))*(hydraulic_head(i,j+1)-hydraulic_head(i,j))/delta_y;
		}
		current_flow_velocity_x(i,Ny-1)=-Harmonic_Mean(mat_cond(i,Ny-1),mat_cond(i+1,Ny-1))*(hydraulic_head(i+1,Ny-1)-hydraulic_head(i,Ny-1))/delta_x;
	}
	for (int j=0;j<Ny-1;j++){
		current_flow_velocity_y(Nx-1,j)=-Harmonic_Mean(mat_cond(Nx-1,j),mat_cond(Nx-1,j+1))*(hydraulic_head(Nx-1,j+1)-hydraulic_head(Nx-1,j))/delta_y;
	}

	for (int j=0;j<Ny;j++){
		// LEFT BORDER
		bc_map=bc_def_epm[make_pair(0,j)];
		if (bc_map[LEFT_BORDER].bc_type==NEUMANN){
			flow_velocity_left[j]=-bc_map[LEFT_BORDER].bc_value;
		}
		else if (bc_map[LEFT_BORDER].bc_type==DIRICHLET){
			flow_velocity_left[j]=-mat_cond(0,j)*(hydraulic_head(0,j)-bc_map[LEFT_BORDER].bc_value)/(delta_x/2.);
		}
		else{cout << "WARNING in FlowVelocityComputationEPM: boundary condition not implemented" << endl;}
		// RIGHT BORDER
		bc_map=bc_def_epm[make_pair(Nx-1,j)];
		if (bc_map[RIGHT_BORDER].bc_type==NEUMANN){
			current_flow_velocity_x(Nx-1,j)=bc_map[RIGHT_BORDER].bc_value;
		}
		else if (bc_map[RIGHT_BORDER].bc_type==DIRICHLET){
			current_flow_velocity_x(Nx-1,j)=-mat_cond(Nx-1,j)*(bc_map[RIGHT_BORDER].bc_value-hydraulic_head(Nx-1,j))/(delta_x/2.);
		}
		else{cout << "WARNING in FlowVelocityComputationEPM: boundary condition not implemented" << endl;}
	}

	for (int i=0;i<Nx;i++){
		// BOTTOM BORDER
		bc_map=bc_def_epm[make_pair(i,0)];
		if (bc_map[BOTTOM_BORDER].bc_type==NEUMANN){
			flow_velocity_bottom[i]=-bc_map[BOTTOM_BORDER].bc_value;
		}
		else if (bc_map[BOTTOM_BORDER].bc_type==DIRICHLET){
			flow_velocity_bottom[i]=-mat_cond(i,0)*(hydraulic_head(i,0)-bc_map[BOTTOM_BORDER].bc_value)/(delta_y/2.);
		}
		else{cout << "WARNING in FlowVelocityComputationEPM: boundary condition not implemented" << endl;}
		// TOP BORDER
		bc_map=bc_def_epm[make_pair(i,Ny-1)];
		if (bc_map[TOP_BORDER].bc_type==NEUMANN){
			current_flow_velocity_y(i,Ny-1)=bc_map[TOP_BORDER].bc_value;
		}
		else if (bc_map[TOP_BORDER].bc_type==DIRICHLET){
			current_flow_velocity_y(i,Ny-1)=-mat_cond(i,Ny-1)*(bc_map[TOP_BORDER].bc_value-hydraulic_head(i,Ny-1))/(delta_y/2.);
		}
		else{cout << "WARNING in FlowVelocityComputationEPM: boundary condition not implemented" << endl;}
	}

	flow_velocity_x=current_flow_velocity_x;flow_velocity_y=current_flow_velocity_y;
}



