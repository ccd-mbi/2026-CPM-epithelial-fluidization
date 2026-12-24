/*
 * Main entry point for the model and simulation described in:
 * "Transient contractility attenuation reprograms epithelial cells into a protrusion-driven state that drives tissue fluidization"
 *
 * This program implements the multicellular dynamics modeled by CPM.
 *
 * Author: T. Hirashima
 * Affiliation: National University of Singapore
 *
 * Date: March 2026
 *
 * Requirements:
 * - C++11 or later
 *
 * Notes:
 * Model parameters and simulation settings are defined in "simulation_config.h".
 */


#include "simulation_config.h"

// Creating Instance
Soshiki tissue;

int main(void){
    double e_all, prob;
    const int MIGRATION_ENERGY_FORM_REPORTED = 2; // linear angular weighting form used for all simulations reported in the manuscript
    time_t time1, time2; //Time variables
    //    double difftime(time_t time2, time_t time1);
    
    time(&time1);
    
    // The driver starts each run in a fresh results directory.
    system("mkdir -p png cell_shape sigma polarity_axis");
    
    if(system("command -v gnuplot >/dev/null 2>&1") == 0){
        gid0=popen("gnuplot", "w");
        fprintf(gid0,"unset key\n");
        fprintf(gid0,"XMAX=%d\nYMAX=%d\n",XMAX,YMAX);
        fprintf(gid0,"RATIO=%lf\n",(double)YMAX/(double)XMAX);
        fprintf(gid0,"unset xtics\n");
        fprintf(gid0,"unset ytics\n");
    }
    else{
        gid0=NULL;
        printf("gnuplot was not found; PNG visualization output will be skipped.\n");
    }
    
    //---- Source of Randomness ---- //
    srand((unsigned int)time(NULL));
    
    /////////////////////////////////////////////////////////////////////////////////////////
    //---- Initialization of "cell" Object ---- //
    /////////////////////////////////////////////////////////////////////////////////////////
    // ----------- Initial Conditions ----------- //
    tissue.SettingInitialParameters();
    InitialConfiguration();
    
    mcs=-1;
    
    // --- Putting volume into array & Getting center of mass --- //
    tissue.GetVolumeAndMass();
    
    initial_sigma_max=sigma_max;
    printf("sigma_max: %d\n", sigma_max);
    
    tissue.GetInitialAxis();
    tissue.GetPeripheryAll();
    tissue.GetCellsInBorder();
    
    mcs=0;
    tissue.AllOutput();
    tissue.TLGnuplot();
    
    // --------------------------------------------------------------------------------------- //
    // --------------------   START OF CELLULAR DYNAMICS  -------------------- //
    // --------------------------------------------------------------------------------------- //
    for(mcs=1; mcs<=MCS_MAX; ++mcs){
        
        if(mcs%100==0)
            printf("- - - - - mcs=%d - - - - -\n", mcs);
        for(step=0; step<16*XMAX*YMAX*ZMAX; step++){
            
            //------ Choosing one site randomly ------ //
            rnd_x= GetRandom(0, XMAX-1); rnd_y= GetRandom(0, YMAX-1); rnd_z=0;
            copy_x=GetRandom(1,3)-2; copy_y=GetRandom(1,3)-2; copy_z=0;
            
            nb_x=rnd_x+copy_x; nb_y=rnd_y+copy_y; nb_z=rnd_z+copy_z;
            
            if(XBND_CONDITION==0){
                if(nb_x==-1)
                    nb_x=0;
                else if(nb_x==XMAX)
                    nb_x=XMAX-1;
            }
            else if(XBND_CONDITION==1){
                if(nb_x==-1)
                    nb_x=XMAX-1;
                else if(nb_x==XMAX)
                    nb_x=0;
            }
            
            if(YBND_CONDITION==0){
                if(nb_y==-1)
                    nb_y=0;
                else if(nb_y==YMAX)
                    nb_y=YMAX-1;
            }
            else if(YBND_CONDITION==1){
                if(nb_y==-1)
                    nb_y=YMAX-1;
                else if(nb_y==YMAX)
                    nb_y=0;
            }
            
            c_neighbor = sigma[0][nb_y][nb_x];
            c = sigma[rnd_z][rnd_y][rnd_x];  // ''sigma' is substituted for 'c' before transition
            
            if(c!= c_neighbor){
                tissue.GetChangeVector(); // (works in Periodic Boundary: 180127）
                
                //------ Calculation of Hamiltonian ------ //
                // All simulations reported in the manuscript use the flag=2 migration-energy form
                // (linear angular weighting; see PolarityContractionProtrusion below).
                e_all = tissue.AdhesionEnergy2D() + tissue.AreaEnergyHarmonic() + tissue.PeripheryEnergy() + tissue.PolarityContractionProtrusion(MIGRATION_ENERGY_FORM_REPORTED);
                
                //------ Probability for State Transition ------ //
                if(e_all >= 0)
                    prob = exp(-(e_all+E_DISS)/TEMPAR);
                else if(e_all < 0)
                    prob = 1.0;
                
                // ---------------------------------------------------------   UPDATE  ---------------------------------------------------------
                if(prob >= rand()/(double)RAND_MAX){
                    
                    //------ Replacing Lattice ------ //
                    sigma[rnd_z][rnd_y][rnd_x] = c_neighbor;
                    
                    tissue.UpdateOfMassAndVolume();
                    tissue.UpdateOfCellsInBorder(); // 180125 add
                    
                    tissue.UpdateOfPeriphery();
                }
                
            }// -- if( (c!= c_neighbor) && (c>0 || c_neighbor>0) )
        }// for - step
        
        //////////////////////////////////////////////////////////////////////////////////
        //-------------------------------- Update of Center of Mass -------------------------------- //
        //////////////////////////////////////////////////////////////////////////////////
        
        if(SMT_MASS_UPDATE_TIME!=0 && mcs%SMT_MASS_UPDATE_TIME==0)
            tissue.SometimesMassUpdate();
        
        tissue.UpdateOfAxis();
        tissue.UpdateOfPrevMass();
        
        if(mcs%TL_TIME==0){
            tissue.AllOutput();
            tissue.TLGnuplot();
        }
    }// mcs loop
    
    //////////////////////////////////////////////////////////////
    //-------------------------------- Output for Graphics -------------------------------- //
    //////////////////////////////////////////////////////////////
    tissue.AllOutput();
    if(gid0!=NULL)
        pclose(gid0);
    time(&time2);
    printf("From Start to Finish: %f second\n", difftime(time2,time1));
}


// ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- //
// -----------------------------------------[[[[[[[[[[[[[[[[[[[[[[[[[ DEFINITION OF FUNCTIONS ]]]]]]]]]]]]]]]]]]]]]]]]]] ----------------------------------------------------------- //
// ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- //

void Soshiki::SettingInitialParameters(){
    for(int i=0; i<CELL_MAX; i++){
        cell[i].mass_x=cell[i].mass_y=cell[i].mass_z=0.0;
        cell[i].prev_mass_x=cell[i].prev_mass_y=cell[i].prev_mass_z=0.0;
        cell[i].axis_x=cell[i].axis_y=cell[i].axis_z=0.0;
        cell[i].volume=0;
        cell[i].prev_volume=0;
        cell[i].ideal_volume=VOLUME;
        
        cell[i].periphery=0;
        //		cell[i].ideal_periphery=2*sqrt(VOLUME*PI);
        cell[i].ideal_periphery=PERIMETER;
        
        cell[i].lam_perimeter = LAM_PERIMETER;
        cell[i].contraction=BASE_CONTRACTION;
        cell[i].protrusion=BASE_PROTRUSION;
        
        for(int j=0; j<NUMB_NEIGHBORS; j++){
            cell[i].neighbors[j][0]=-1;
            cell[i].neighbors[j][1]=0;
        }
        cell[i].numb_neighbors=0;
        
        cell[i].x_border_bt_numb=0;cell[i].x_border_up_numb=0;cell[i].y_border_bt_numb=0;cell[i].y_border_up_numb=0; // 180125 add
        cell[i].x_border=0; cell[i].y_border=0;
    }
    
    for(int i=0; i<XMAX; i++){
        for(int j=0; j<YMAX; j++){
            for(int k=0; k<ZMAX; k++){
                sigma[k][j][i]=0;
            }
        }
    }
}

void InitialConfiguration(void){
    int x_init=XMAX-(x_numb_cells*cell_length), y_init=0;
    for(int m=0; m<x_numb_cells; m++){
        for(int i=x_init+m*cell_length; i<x_init+(m+1)*cell_length; i++){
            for(int n=0; n<y_numb_cells; n++){
                for(int j=y_init+n*cell_length; j<y_init+(n+1)*cell_length; j++){
                    sigma[0][j][i]=y_numb_cells*m+(n+1);
                }
            }
        }
    }
}

void Soshiki::SometimesMassUpdate(){
    
    for(int l=1; l<=sigma_max; l++){
        cell[l].mass_x=0.0; cell[l].mass_y=0.0; cell[l].mass_z=0.0;
        cell[l].volume=0.0;
    }
    
    int ii, jj;
    for(int i=0; i<XMAX; i++){
        for(int j=0; j<YMAX; j++){
            for(int k=0; k<ZMAX; k++){
                int l=sigma[k][j][i];
                if(l>0){
                    ii=i; jj=j;
                    if(XBND_CONDITION==1){
                        if(cell[l].x_border==1 && i<XMAX/4)
                            ii=XMAX+i;
                    }
                    if(YBND_CONDITION==1){
                        if(cell[l].y_border==1 && j<YMAX/4)
                            jj=YMAX+j;
                    }
                    cell[l].mass_x+=ii; cell[l].mass_y+=jj;// cell[l].mass_z+=k;
                    cell[l].volume++;
                }
            }
        }
    }
    // -- getting center of mass
    for(int i=1; i<=sigma_max; i++){ // -- the case when l=0 is sigma=-1
        if(cell[i].volume!=0){
            cell[i].mass_x=cell[i].mass_x/(double)cell[i].volume;
            cell[i].mass_y=cell[i].mass_y/(double)cell[i].volume;
            //			cell[i].mass_z=cell[i].mass_z/(double)cell[i].volume;
        }
        else if(cell[i].volume==0){
            cell[i].mass_x=0; cell[i].mass_y=0; cell[i].mass_z=0;
        }
        
        if(XBND_CONDITION==1){
            if(cell[i].mass_x>XMAX-1)
                cell[i].mass_x -= XMAX-1;
        }
        if(YBND_CONDITION==1){
            if(cell[i].mass_y>YMAX-1)
                cell[i].mass_y -= YMAX-1;
        }
    }
}

void Soshiki::GetVolumeAndMass(void){
    int xmin=XMAX-1, xmax=0, ymin=YMAX-1, ymax=0, zmin=ZMAX-1, zmax=0;
    
    sigma_max=0;
    for(int i=0; i<XMAX; i++){
        for(int j=0; j<YMAX; j++){
            for(int k=0; k<ZMAX; k++){
                // -- finding sigma_max
                if(sigma[k][j][i]>sigma_max)
                    sigma_max=sigma[k][j][i];
                // -- getting volume
                int l=sigma[k][j][i];
                if(l>0){
                    cell[l].mass_x+=i; cell[l].mass_y+=j; cell[l].mass_z+=k;
                    cell[l].volume++;
                }
                else if(l==-1){
                    cell[0].mass_x+=i; cell[0].mass_y+=j; cell[0].mass_z+=k;
                    cell[0].volume++;
                }
                // -- getting min & max of position
                if(sigma[k][j][i]>0){
                    if(xmax<i) xmax=i;
                    if(xmin>i) xmin=i;
                    if(ymax<j) ymax=j;
                    if(ymin>j) ymin=j;
                    if(zmax<k) zmax=k;
                    if(zmin>k) zmin=k;
                }
            }
        }
    }
    
    // -- output of sigma_max
    if(sigma_max>=CELL_MAX){
        printf("sigma_max is over the maximum\n");
    }
    // -- getting center of mass
    for(int i=1; i<=sigma_max; i++){ // -- the case when l=0 is sigma=-1
        if(cell[i].volume!=0){
            cell[i].mass_x=cell[i].mass_x/(double)cell[i].volume;
            cell[i].mass_y=cell[i].mass_y/(double)cell[i].volume;
            cell[i].mass_z=cell[i].mass_z/(double)cell[i].volume;
        }
        else if(cell[i].volume==0){
            cell[i].mass_x=0;
            cell[i].mass_y=0;
            cell[i].mass_z=0;
        }
        cell[i].prev_mass_x=cell[i].mass_x;
        cell[i].prev_mass_y=cell[i].mass_y;
        cell[i].prev_mass_z=cell[i].mass_z;
        
        cell[i].prev_volume=cell[i].volume;
    }
    /*	// -- output of min&max positions
     printf("xmin=%d, xmax=%d\n", xmin, xmax);
     printf("ymin=%d, ymax=%d\n", ymin, ymax);
     printf("zmin=%d, zmax=%d\n", zmin, zmax);
     //	*/
    // -- check point if liquid are immersed inside
    //		return 0;
}

int LatticeOnPeriphery(int x, int y, int l){
    int flag=0, tmp_x, tmp_y;
    for(int i=-1; i<=1; i++){
        for(int j=-1; j<=1; j++){
            if( !(i==0 && j==0) ){
                tmp_x=x+i; tmp_y=y+j;
                
                if(XBND_CONDITION==1){
                    if(x==0 && i==-1)
                        tmp_x=XMAX-1;
                    else if(x==XMAX-1 && i==1)
                        tmp_x=0;
                }
                if(YBND_CONDITION==1){
                    if(y==0 && j==-1)
                        tmp_y=YMAX-1;
                    else if(y==YMAX-1 && j==1)
                        tmp_y=0;
                }
                
                if(sigma[0][tmp_y][tmp_x]!=l || !(0<=tmp_x && tmp_x<XMAX && 0<=tmp_y && tmp_y<YMAX)){
                    flag=1;
                    break;
                }
            }
        }
    }
    return flag;
}

void Soshiki::GetPeripheryAll(void){
    int cnt;
    for(int s=1; s<=sigma_max; s++){
        cnt=0;
        for(int i=0; i<XMAX; i++){
            for(int j=0; j<YMAX; j++){
                if(sigma[0][j][i]==s)
                    cnt+=LatticeOnPeriphery(i, j, s);
            }
        }
        cell[s].periphery=cnt;
    }
}

void Soshiki::GetInitialAxis(void){
    double length;
    
    for(int i=1; i<=sigma_max; i++){
        cell[i].axis_x=rand()/(double)RAND_MAX*2-1.0;
        cell[i].axis_y=rand()/(double)RAND_MAX*2-1.0;
        cell[i].axis_z=0.0;
        length=Distance(cell[i].axis_x, cell[i].axis_y, 0, 0, 0, 0);
        cell[i].axis_x/=length; cell[i].axis_y/=length;
    }
}

// 180130 add; this function works in every mcs //
void Soshiki::UpdateOfAxis(){
    double mass_length, axis_theta, rand_theta, mass_trans_x, mass_trans_y, axis_x, axis_y, axis_length;
    
    for(int i=1; i<=sigma_max; i++){
        cell[i].prev_axis_x=cell[i].axis_x;
        cell[i].prev_axis_y=cell[i].axis_y;
        
        mass_trans_x=(cell[i].mass_x - cell[i].prev_mass_x);
        mass_trans_y=(cell[i].mass_y - cell[i].prev_mass_y);
        
        if(XBND_CONDITION==1){
            if(cell[i].mass_x<XMAX/4 && cell[i].prev_mass_x>XMAX/4*3)
                mass_trans_x+= XMAX;
            else if(cell[i].mass_x>XMAX/4*3 && cell[i].prev_mass_x<XMAX/4)
                mass_trans_x-= XMAX;
        }
        if(YBND_CONDITION==1){
            if(cell[i].mass_y<YMAX/4 && cell[i].prev_mass_y>YMAX/4*3)
                mass_trans_y+= YMAX;
            else if(cell[i].mass_y>YMAX/4*3 && cell[i].prev_mass_y<YMAX/4)
                mass_trans_y-= YMAX;
        }
        
        axis_theta = atan2(cell[i].axis_y, cell[i].axis_x); // [-PI, PI]
        rand_theta = random_axis2(engine); // Gaussian noise, [radian]
        mass_length = Distance(mass_trans_x,mass_trans_y,0,0,0,0);
        
        if(mass_length!=0){
            axis_x = cell[i].axis_x + AXIS_WEIGHT*mass_length/sqrt(cell[i].volume)*(mass_trans_x/mass_length - cell[i].axis_x) + AXIS_NOISE*cos(rand_theta+axis_theta);
            axis_y = cell[i].axis_y + AXIS_WEIGHT*mass_length/sqrt(cell[i].volume)*(mass_trans_y/mass_length - cell[i].axis_y) + AXIS_NOISE*sin(rand_theta+axis_theta);
        }
        else{
            axis_x = cell[i].axis_x + sqrt(2*AXIS_NOISE)*cos(rand_theta+axis_theta);
            axis_y = cell[i].axis_y + sqrt(2*AXIS_NOISE)*sin(rand_theta+axis_theta);
        }
        
        axis_length = Distance(axis_x, axis_y,0,0,0,0);
        cell[i].axis_x = axis_x/axis_length;
        cell[i].axis_y = axis_y/axis_length;
        
    }
}

void Soshiki::UpdateOfMassAndVolume(){
    double main_x, main_y, length;
    
    if(c>0){
        
        main_x = rnd_x;  main_y = rnd_y;
        
        if(cell[c].volume==1)
            cell[c].mass_x=cell[c].mass_y=cell[c].mass_z=0;
        else if(cell[c].volume<=0)
            printf("\n\n\nproblem, this should not be happened\n\n\n");
        else{
            
            if(XBND_CONDITION==1){
                if(cell[c].mass_x<XMAX/4 && rnd_x>XMAX/4*3)
                    main_x = rnd_x - XMAX;
                else if(cell[c].mass_x>XMAX/4*3 && rnd_x<XMAX/4)
                    main_x = XMAX + rnd_x;
            }
            if(YBND_CONDITION==1){
                if(cell[c].mass_y<YMAX/4 && rnd_y>YMAX/4*3)
                    main_y = rnd_y - YMAX;
                else if(cell[c].mass_y>YMAX/4*3 && rnd_y<YMAX/4)
                    main_y = YMAX + rnd_y;
            }
            
            cell[c].mass_x = (cell[c].mass_x*(double)cell[c].volume - (double)main_x)/((double)cell[c].volume-1);
            cell[c].mass_y = (cell[c].mass_y*(double)cell[c].volume - (double)main_y)/((double)cell[c].volume-1);
            //	cell[c].mass_z = (cell[c].mass_z*(double)cell[c].volume - (double)main_z)/((double)cell[c].volume-1);
            
            if(XBND_CONDITION==1){
                if(cell[c].mass_x<0)
                    cell[c].mass_x += XMAX-1;
                else if(cell[c].mass_x>XMAX-1)
                    cell[c].mass_x -= XMAX-1;
            }
            if(YBND_CONDITION==1){
                if(cell[c].mass_y<0)
                    cell[c].mass_y += YMAX-1;
                else if(cell[c].mass_y>YMAX-1)
                    cell[c].mass_y -= YMAX-1;
            }
        }
        cell[c].volume--;
    }
    
    if(c_neighbor>0){
        
        main_x = rnd_x;  main_y = rnd_y;
        
        if(XBND_CONDITION==1){
            if(cell[c_neighbor].mass_x<XMAX/4 && rnd_x>XMAX/4*3)
                main_x = rnd_x - XMAX;
            else if(cell[c_neighbor].mass_x>XMAX/4*3 && rnd_x<XMAX/4)
                main_x = XMAX + rnd_x;
        }
        if(YBND_CONDITION==1){
            if(cell[c_neighbor].mass_y<YMAX/4 && rnd_y>YMAX/4*3)
                main_y = rnd_y - YMAX;
            else if(cell[c_neighbor].mass_y>YMAX/4*3 && rnd_y<YMAX/4)
                main_y = YMAX + rnd_y;
        }
        
        cell[c_neighbor].mass_x = (cell[c_neighbor].mass_x*(double)cell[c_neighbor].volume + (double)main_x)/((double)cell[c_neighbor].volume+1);
        cell[c_neighbor].mass_y = (cell[c_neighbor].mass_y*(double)cell[c_neighbor].volume + (double)main_y)/((double)cell[c_neighbor].volume+1);
        //		cell[c_neighbor].mass_z = (cell[c_neighbor].mass_z*(double)cell[c_neighbor].volume + (double)main_z)/((double)cell[c_neighbor].volume+1);
        
        
        if(XBND_CONDITION==1){
            if(cell[c_neighbor].mass_x<0)
                cell[c_neighbor].mass_x += XMAX-1;
            else if(cell[c_neighbor].mass_x>XMAX-1)
                cell[c_neighbor].mass_x -= XMAX-1;
        }
        if(YBND_CONDITION==1){
            if(cell[c_neighbor].mass_y<0)
                cell[c_neighbor].mass_y += YMAX-1;
            else if(cell[c_neighbor].mass_y>YMAX-1)
                cell[c_neighbor].mass_y -= YMAX-1;
        }
        cell[c_neighbor].volume++;
    }
    
}


void Soshiki::GetCellsInBorder(){ // 180125 added
    if(XBND_CONDITION==1){
        for(int j=0; j<YMAX; j++){
            cell[sigma[0][j][0]].x_border_bt_numb++;
            cell[sigma[0][j][XMAX-1]].x_border_up_numb++;
        }
    }
    if(YBND_CONDITION==1){
        for(int i=0; i<XMAX; i++){
            cell[sigma[0][0][i]].y_border_bt_numb++;
            cell[sigma[0][YMAX-1][i]].y_border_up_numb++;
        }
    }
}

void Soshiki::UpdateOfCellsInBorder(){
    
    // Update of "border_(bt/up)_numb"
    if(XBND_CONDITION==1){
        if(c>0){
            if(rnd_x==0)
                cell[c].x_border_bt_numb--;
            else if(rnd_x==XMAX-1)
                cell[c].x_border_up_numb--;
        }
        if(c_neighbor>0){
            if(rnd_x==0)
                cell[c_neighbor].x_border_bt_numb++;
            else if(rnd_x==XMAX-1)
                cell[c_neighbor].x_border_up_numb++;
        }
    }
    if(YBND_CONDITION==1){
        if(c>0){
            if(rnd_y==0)
                cell[c].y_border_bt_numb--;
            else if(rnd_y==YMAX-1)
                cell[c].y_border_up_numb--;
        }
        if(c_neighbor>0){
            if(rnd_y==0)
                cell[c_neighbor].y_border_bt_numb++;
            else if(rnd_y==YMAX-1)
                cell[c_neighbor].y_border_up_numb++;
        }
    }
    
    // Update of "x_border/y_border"
    if(XBND_CONDITION==1){
        if(c>0){
            if(cell[c].x_border==1){
                if(cell[c].x_border_bt_numb==0 || cell[c].x_border_up_numb==0) //180201 checked for success
                    cell[c].x_border=0;
            }
        }
        if(c_neighbor>0){
            if(cell[c_neighbor].x_border==0){
                if((rnd_x==0&&nb_x==XMAX-1) || (rnd_x==XMAX-1&&nb_x==0))
                    cell[c_neighbor].x_border=1;
            }
        }
    }
    if(YBND_CONDITION==1){
        if(c>0){
            if(cell[c].y_border==1){
                if(cell[c].y_border_bt_numb==0 || cell[c].y_border_up_numb==0) //180201 checked for success
                    cell[c].y_border=0;
            }
        }
        if(c_neighbor>0){
            if(cell[c_neighbor].y_border==0){
                if((rnd_y==0&&nb_y==YMAX-1) || (rnd_y==YMAX-1&&nb_y==0))
                    cell[c_neighbor].y_border=1;
            }
        }
    }
    
}

void Soshiki::UpdateOfPeriphery(void){
    if(c>0){
        cell[c].periphery+=delta_c;
    }
    if(c_neighbor>0){
        cell[c_neighbor].periphery+=delta_c_neighbor;
    }
}

void Soshiki::UpdateOfPrevMass(void){
    for(int i=1; i<=sigma_max; i++){
        cell[i].prev_mass_x=cell[i].mass_x;
        cell[i].prev_mass_y=cell[i].mass_y;
    }
}

double Soshiki::AdhesionEnergy2D(void){
    double e_adhesion=0.0, new_e_adhesion=0.0;
    int temp_c, tmp_x, tmp_y;
    bool flag;
    
    for(int i=-1; i<=1; i++){
        for(int j=-1; j<=1; j++){
            flag=0;
            
            if( !(i==0 && j==0) ){
                
                tmp_x=rnd_x+i; tmp_y=rnd_y+j;
                
                if(XBND_CONDITION==1){
                    if(tmp_x==-1)
                        tmp_x=XMAX-1;
                    else if(tmp_x==XMAX)
                        tmp_x=0;
                }
                else if(XBND_CONDITION==0){
                    if(tmp_x==-1 || tmp_x==XMAX)
                        flag=1;
                }
                if(YBND_CONDITION==1){
                    if(tmp_y==-1)
                        tmp_y=YMAX-1;
                    else if(tmp_y==YMAX)
                        tmp_y=0;
                }
                else if(YBND_CONDITION==0){
                    if(tmp_y==-1 || tmp_y==YMAX)
                        flag=1;
                }
                
                if(flag==1){
                    if(c>0)
                        e_adhesion += J_EW;
                    if(c_neighbor>0)
                        new_e_adhesion += J_EW;
                }
                else{
                    temp_c=sigma[0][tmp_y][tmp_x];
                    
                    if( c != temp_c){
                        if(c>0 && temp_c>0)
                            e_adhesion += J_EE;
                        else if( (c>0 && temp_c==0) || (c==0 && temp_c>0) )
                            e_adhesion += J_EM;
                    }
                    
                    if( c_neighbor != temp_c){
                        if(c_neighbor>0 && temp_c>0)
                            new_e_adhesion += J_EE;
                        else if( (c_neighbor>0 && temp_c==0) || (c_neighbor==0 && temp_c>0) )
                            new_e_adhesion += J_EM;
                        
                    }
                }
            }
        }// the end of "loop-j"
    }// the end of "loop-i
    return new_e_adhesion - e_adhesion;
}

double Soshiki::AreaEnergyHarmonic(void){
    double e_volume=0.0, e_liquid_volume=0.0;
    if(c>0)
        e_volume += (1 -2*(cell[c].volume - cell[c].ideal_volume) );
    if(c_neighbor>0)
        e_volume += (2*(cell[c_neighbor].volume - cell[c_neighbor].ideal_volume) +1);
    
    return LAM_VOLUME*e_volume;// + LAM_LIQ_VOLUME*e_liquid_volume;
}

double Soshiki::PeripheryEnergy(void){
    double e_perimeter=0.0;
    
    delta_c=delta_c_neighbor=0;
    
    if(c>0){
        delta_c=GetDeltaPeriphery(0); // if 'c', flag = 0
        e_perimeter+= cell[c].lam_perimeter * delta_c*(2*cell[c].periphery -2*cell[c].ideal_periphery +delta_c);
    }
    if(c_neighbor>0){
        delta_c_neighbor=GetDeltaPeriphery(1); // if 'c_neighbor', flag = 1
        e_perimeter+= cell[c_neighbor].lam_perimeter * delta_c_neighbor*(2*cell[c_neighbor].periphery -2*cell[c_neighbor].ideal_periphery +delta_c_neighbor);
    }
    return e_perimeter;
}


// Migration-energy term for polarity-dependent contraction/protrusion.
// flag=2 is the linear angular weighting form used for all simulations reported in the manuscript.
// flag=1 is retained only as an unused legacy alternative.
double Soshiki::PolarityContractionProtrusion(int flag){
    double e_contraction=0.0, e_protrusion=0.0;
    double angle=0.0;
    double x, y;
    
    delta_c=delta_c_neighbor=0;
    
    // flag=1 corresponds to an unused legacy P^2-type form.
    // flag=2 corresponds to the P^1 / linear angular weighting form used for the reported results.
    
    if(flag==1){
        if(c>0){
            delta_c=GetDeltaPeriphery(0); // if 'c', flag = 0
            angle = GetPolarityAngle(c,0);
            
            if(angle<0)
                e_contraction+= cell[c].contraction * fabs(angle) * delta_c*(2*cell[c].periphery +delta_c);
            else if(angle>0)
                e_protrusion-= cell[c].protrusion * angle * delta_c*(2*cell[c].periphery +delta_c);
        }
        if(c_neighbor>0){
            delta_c_neighbor=GetDeltaPeriphery(1); // if 'c_neighbor', flag = 1
            angle = GetPolarityAngle(c_neighbor,1);
            
            if(angle<0)
                e_contraction+= cell[c_neighbor].contraction * fabs(angle) * delta_c_neighbor*(2*cell[c_neighbor].periphery +delta_c_neighbor);
            else if(angle>0)
                e_protrusion-= cell[c_neighbor].protrusion * angle * delta_c_neighbor*(2*cell[c_neighbor].periphery +delta_c_neighbor);
        }
    }
    else if(flag==2){
        if(c>0){
            delta_c = GetDeltaPeriphery(0); // if 'c', flag = 0
            angle = GetPolarityAngle(c,0);
            
            x = (PI-fabs(acos(angle)));
            y = -2/PI * POL_WEIGHT * x + 1;
            if(y>0)
                e_contraction += cell[c].contraction * y * delta_c;
            
            x = fabs(acos(angle));
            y = -2/PI * POL_WEIGHT * x + 1;
            if(y>0)
                e_protrusion -= cell[c].protrusion * y * delta_c;
            
        }
        
        if(c_neighbor>0){
            delta_c_neighbor=GetDeltaPeriphery(1); // if 'c_neighbor', flag = 1
            angle = GetPolarityAngle(c_neighbor,1);
            
            x = (PI-fabs(acos(angle)));
            y = -2/PI * POL_WEIGHT * x + 1;
            if(y>0)
                e_contraction += cell[c_neighbor].contraction * y * delta_c_neighbor;
            
            x = fabs(acos(angle));
            y = -2/PI * POL_WEIGHT * x + 1;
            if(y>0)
                e_protrusion -= cell[c_neighbor].protrusion * y * delta_c_neighbor;
            
        }
    }
    
    return e_contraction + e_protrusion;
}


int GetDeltaPeriphery(bool flag){
    // flag=0 for "c" and flag=1 for "c_neighbor"
    int tmp_x, tmp_y, tmp_z, after_cnt=0, before_cnt=0, delta;
    
    if(flag==0){
        for(int i=-1; i<=1; i++){
            for(int j=-1; j<=1; j++){
                tmp_x=rnd_x+i; tmp_y=rnd_y+j;
                
                if(XBND_CONDITION==1){
                    if(rnd_x==0 && i==-1)
                        tmp_x=XMAX-1;
                    else if(rnd_x==XMAX-1 && i==1)
                        tmp_x=0;
                }
                if(YBND_CONDITION==1){
                    if(rnd_y==0 && j==-1)
                        tmp_y=YMAX-1;
                    else if(rnd_y==YMAX-1 && j==1)
                        tmp_y=0;
                }
                
                if(!(i==0 && j==0) && 0<=tmp_x && tmp_x<XMAX && 0<=tmp_y && tmp_y<YMAX){
                    if(sigma[0][tmp_y][tmp_x]==c){
                        before_cnt+=LatticeOnPeriphery(tmp_x, tmp_y, c);
                        sigma[0][rnd_y][rnd_x]=c_neighbor;
                        after_cnt+=LatticeOnPeriphery(tmp_x, tmp_y, c);
                        sigma[0][rnd_y][rnd_x]=c; // 170706 add: order is important, don't move this ahead.
                    }
                }
            }
        }
        delta=after_cnt -(before_cnt+1);
    }
    else if(flag==1){
        for(int i=-1; i<=1; i++){
            for(int j=-1; j<=1; j++){
                tmp_x=rnd_x+i; tmp_y=rnd_y+j;
                
                if(XBND_CONDITION==1){
                    if(rnd_x==0 && i==-1)
                        tmp_x=XMAX-1;
                    else if(rnd_x==XMAX-1 && i==1)
                        tmp_x=0;
                }
                if(YBND_CONDITION==1){
                    if(rnd_y==0 && j==-1)
                        tmp_y=YMAX-1;
                    else if(rnd_y==YMAX-1 && j==1)
                        tmp_y=0;
                }
                
                if(!(i==0 && j==0) && 0<=tmp_x && tmp_x<XMAX && 0<=tmp_y && tmp_y<YMAX){
                    if(sigma[0][tmp_y][tmp_x]==c_neighbor){
                        before_cnt+=LatticeOnPeriphery(tmp_x, tmp_y, c_neighbor);
                        sigma[0][rnd_y][rnd_x]=c_neighbor;
                        after_cnt+=LatticeOnPeriphery(tmp_x, tmp_y, c_neighbor);
                        sigma[0][rnd_y][rnd_x]=c; // 170706 add: order is important, don't move this ahead.
                    }
                }
            }
        }
        delta=after_cnt + LatticeOnPeriphery(rnd_x, rnd_y, c_neighbor) -before_cnt;
    }
    return delta;
}

double Soshiki::GetPolarityAngle(int s, bool flag){
    
    double length;
    double vec_x, vec_y;
    int tmp_x, tmp_y, tmp_z;
    if(flag==0){
        tmp_x=rnd_x;
        tmp_y=rnd_y;
        tmp_z=0;
        
        if(XBND_CONDITION==1){
            if(rnd_x<XMAX/4 && XMAX/4*3<cell[s].mass_x)
                tmp_x=rnd_x+XMAX;
            else if(cell[s].mass_x<XMAX/4 && XMAX/4*3<rnd_x)
                tmp_x=rnd_x-XMAX;
        }
        if(YBND_CONDITION==1){
            if(rnd_y<YMAX/4 && YMAX/4*3<cell[s].mass_y)
                tmp_y=rnd_y+YMAX;
            else if(cell[s].mass_y<YMAX/4 && YMAX/4*3<rnd_y)
                tmp_y=rnd_y-YMAX;
        }
        
        length= Distance(tmp_x, tmp_y, tmp_z, cell[s].mass_x, cell[s].mass_y, cell[s].mass_z);
        vec_x= (tmp_x -cell[s].mass_x)/length;
        vec_y= (tmp_y -cell[s].mass_y)/length;
    }
    else if(flag==1){
        tmp_x=nb_x;
        tmp_y=nb_y;
        tmp_z=0;
        
        if(XBND_CONDITION==1){
            if(nb_x<XMAX/4 && XMAX/4*3<cell[s].mass_x)
                tmp_x=nb_x+XMAX;
            else if(cell[s].mass_x<XMAX/4 && XMAX/4*3<nb_x)
                tmp_x=nb_x-XMAX;
        }
        if(YBND_CONDITION==1){
            if(nb_y<YMAX/4 && YMAX/4*3<cell[s].mass_y)
                tmp_y=nb_y+YMAX;
            else if(cell[s].mass_y<YMAX/4 && YMAX/4*3<nb_y)
                tmp_y=nb_y-YMAX;
        }
        
        length= Distance(tmp_x, tmp_y, tmp_z, cell[s].mass_x, cell[s].mass_y, cell[s].mass_z);
        vec_x= (tmp_x -cell[s].mass_x)/length;
        vec_y= (tmp_y -cell[s].mass_y)/length;
    }
    
    return cell[s].axis_x*vec_x + cell[s].axis_y*vec_y;
}

void Soshiki::GetChangeVector(void){
    // For periodic boundary conditions, vectors are computed relative to the position of each cell’s centroid.
    double length, tmp_x, tmp_y;
    if(c>0){
        
        if(XBND_CONDITION==0)
            tmp_x=(double)rnd_x;
        else if(XBND_CONDITION==1){
            if(rnd_x<XMAX/4 && XMAX/4*3<cell[c].mass_x)
                tmp_x=(double)(rnd_x+XMAX);
            else if(cell[c].mass_x<XMAX/4 && XMAX/4*3<rnd_x)
                tmp_x=(double)(rnd_x-XMAX);
            else
                tmp_x=(double)rnd_x;
        }
        
        if(YBND_CONDITION==0)
            tmp_y=(double)rnd_y;
        else if(YBND_CONDITION==1){
            if(rnd_y<YMAX/4 && YMAX/4*3<cell[c].mass_y)
                tmp_y=(double)(rnd_y+YMAX);
            else if(cell[c].mass_y<YMAX/4 && YMAX/4*3<rnd_y)
                tmp_y=(double)(rnd_y-YMAX);
            else
                tmp_y=(double)rnd_y;
        }
        
        change_c_x= (cell[c].mass_x*(double)cell[c].volume - (double)tmp_x)/((double)cell[c].volume-1) - cell[c].mass_x;
        change_c_y= (cell[c].mass_y*(double)cell[c].volume - (double)tmp_y)/((double)cell[c].volume-1) - cell[c].mass_y;
        
        length=Distance(change_c_x, change_c_y, change_c_z, 0, 0, 0);
        if(length!=0){
            change_c_x/=length; change_c_y/=length; change_c_z/=length;
        }
        else if(length==0){
            change_c_x=0.0; change_c_y=0.0; change_c_z=0.0;
        }
    }
    if(c_neighbor>0){
        
        if(XBND_CONDITION==0)
            tmp_x=(double)rnd_x;
        else if(XBND_CONDITION==1){
            if(rnd_x<XMAX/4 && XMAX/4*3<cell[c_neighbor].mass_x)
                tmp_x=(double)(rnd_x+XMAX);
            else if(cell[c_neighbor].mass_x<XMAX/4 && XMAX/4*3<rnd_x)
                tmp_x=(double)(rnd_x-XMAX);
            else
                tmp_x=(double)rnd_x;
        }
        
        if(YBND_CONDITION==0)
            tmp_y=(double)rnd_y;
        else if(YBND_CONDITION==1){
            if(rnd_y<YMAX/4 && YMAX/4*3<cell[c_neighbor].mass_y)
                tmp_y=(double)(rnd_y+YMAX);
            else if(cell[c_neighbor].mass_y<YMAX/4 && YMAX/4*3<rnd_y)
                tmp_y=(double)(rnd_y-YMAX);
            else
                tmp_y=(double)rnd_y;
        }
        
        change_cnei_x= (cell[c_neighbor].mass_x*(double)cell[c_neighbor].volume + (double)tmp_x)/((double)cell[c_neighbor].volume+1) - cell[c_neighbor].mass_x;
        change_cnei_y= (cell[c_neighbor].mass_y*(double)cell[c_neighbor].volume + (double)tmp_y)/((double)cell[c_neighbor].volume+1) - cell[c_neighbor].mass_y;
        
        length=Distance(change_cnei_x, change_cnei_y, change_cnei_z, 0, 0, 0);
        if(length!=0){
            change_cnei_x/=length; change_cnei_y/=length; change_cnei_z/=length;
        }
        else if(length==0){
            change_cnei_x=0.0; change_cnei_y=0.0; change_cnei_z=0.0;
        }
    }
}

void Soshiki::AllOutput(void){
    FILE *fp1;
    char fname1[50];
    
    // Write each saved frame into the polarity_axis directory of the run output.
    snprintf(fname1, sizeof(fname1), "polarity_axis/pol_axis%d.dat", mcs);
    fp1=fopen(fname1, "w");
    
    if(mcs>=0){
        double coeff=0.5;
        for(int l=1; l<=sigma_max; l++){
            fprintf(fp1, "%lf\t%lf\t%lf\t%lf\n",cell[l].mass_x, cell[l].mass_y, coeff*sqrt(VOLUME)*cell[l].axis_x, coeff*sqrt(VOLUME)*cell[l].axis_y);
        }
    }
    fclose(fp1);
    
    snprintf(fname1, sizeof(fname1), "sigma/sigma%d.dat", mcs);
    fp1=fopen(fname1,"w");
    
    int l;
    for(int i=0; i<XMAX; i++){
        for(int j=0; j<YMAX; j++){
            for(int k=0; k<ZMAX; k++){
                l=sigma[k][j][i];
                fprintf(fp1, "%d\n", l);
            }
        }
        fprintf(fp1, "\n");
    }
    fclose(fp1);
    
    snprintf(fname1, sizeof(fname1), "cell_shape/cell_shape%d.dat", mcs);
    fp1=fopen(fname1, "w");
    
    for(int i=0; i<XMAX; i++){
        for(int j=0; j<YMAX; j++){
            if(i < XMAX - 1 && sigma[0][j][i] != sigma[0][j][i+1]){
                fprintf(fp1, "%d\t%d\n", i+1, j);
                fprintf(fp1, "%d\t%d\n", i+1, j+1);
                fprintf(fp1, "\n");
            }
            if(j < YMAX - 1 && sigma[0][j][i] != sigma[0][j+1][i]){
                fprintf(fp1, "%d\t%d\n", i, j+1);
                fprintf(fp1, "%d\t%d\n", i+1, j+1);
                fprintf(fp1, "\n");
            }
        }
    }
    
    fclose(fp1);
}

void Soshiki::TLGnuplot(){
    if(gid0==NULL)
        return;

    fprintf(gid0, "set terminal pngcairo size 1024,768\n");
    fprintf(gid0, "set output 'png/%d.png'\n", mcs);
    
    fprintf(gid0,"set size ratio RATIO\n");
    fprintf(gid0,
            "plot [0:XMAX][0:YMAX] 'cell_shape/cell_shape%d.dat' w l lw 1.5 lt 8, 'polarity_axis/pol_axis%d.dat' using 1:2:3:4 with vectors lt 3 lw 1.5\n", mcs, mcs);
    
    fflush(gid0);
}
