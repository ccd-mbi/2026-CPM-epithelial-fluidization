#ifndef SIMULATION_CONFIG_H
#define SIMULATION_CONFIG_H

#include <stdio.h>
#include <cstdlib>
#include <cmath>
#include <ctime>
#include <random>

const int XBND_CONDITION = 1; // 0: fixed, 1: periodic
const int YBND_CONDITION = 1; // 0: fixed, 1: periodic

// Cellular Dynamics //
const int cell_length = 8;
const int x_numb_cells = 40;
const int y_numb_cells = 40;

const int XMAX = 320;
const int YMAX = 320;
const int ZMAX = 1;
const int VOLUME = 64;
const int PERIMETER = 32;

const int TL_TIME = 5;
#ifndef CPM_MCS_MAX
#define CPM_MCS_MAX (2 * 60 * 19 * 2 + 2 * TL_TIME)
#endif
const int MCS_MAX = CPM_MCS_MAX; // Reported setting unless explicitly overridden for a smoke test.
const int SMT_MASS_UPDATE_TIME = 60 * 1;

double J_EE = 2;
double J_EM = 2;
double J_EW = J_EE; // W means wall

double LAM_VOLUME = 1.0;
double LAM_PERIMETER = 0.01;

double BASE_CONTRACTION = 0.0;
double BASE_PROTRUSION = 1.0;

double POL_WEIGHT = 1.0;
double AXIS_WEIGHT = 1.0;
double AXIS_NOISE = 0.2;

double TEMPAR = 1.0;
const double E_DISS = 0.0;

const int CELL_MAX = x_numb_cells * y_numb_cells * 2;
const int NUMB_NEIGHBORS = 10;

const double PI = 3.141592653589793;

///////////////////////////////////
// -- class -- //
///////////////////////////////////
class Saibou{
public:
    int volume, ideal_volume, prev_volume;
    int periphery, ideal_periphery;

    int neighbors[NUMB_NEIGHBORS][2];
    int numb_neighbors;

    double mass_x, mass_y, mass_z;
    double prev_mass_x, prev_mass_y, prev_mass_z;

    double axis_x, axis_y, axis_z;
    double prev_axis_x, prev_axis_y, prev_axis_z;

    double lam_perimeter;
    double contraction;
    double protrusion;

    bool x_border, y_border;
    int x_border_bt_numb, x_border_up_numb, y_border_bt_numb, y_border_up_numb;
};

class Soshiki{
    Saibou cell[CELL_MAX];

public:
    void SettingInitialParameters(void);

    double AdhesionEnergy2D(void);
    double AreaEnergyHarmonic(void);
    double PeripheryEnergy(void);
    double PolarityContractionProtrusion(int);
    double GetPolarityAngle(int, bool);

    void UpdateOfMassAndVolume(void);
    void UpdateOfPeriphery(void);
    void UpdateOfAxis(void);
    void UpdateOfCellsInBorder(void);
    void UpdateOfPrevMass(void);

    void GetVolumeAndMass(void);
    void GetPeripheryAll(void);
    void GetInitialAxis(void);
    void GetChangeVector(void);
    void SometimesMassUpdate(void);
    void GetCellsInBorder(void);

    // For Output //
    void AllOutput(void);
    void TLGnuplot(void);
};

///////////////////////////////////
// Function prototype declarations
///////////////////////////////////
void InitialConfiguration(void);
int LatticeOnPeriphery(int, int, int);
int GetDeltaPeriphery(bool);

///////////////////////////////////
// Inline Functions //
///////////////////////////////////
inline double Distance(double x1, double y1, double z1,
                       double x2, double y2, double z2){
    return sqrt((x1 - x2) * (x1 - x2)
              + (y1 - y2) * (y1 - y2)
              + (z1 - z2) * (z1 - z2));
}

inline int GetRandom(int min, int max){
    return min + (int)(rand() * (max - min + 1.0) / (1.0 + RAND_MAX));
}

///////////////////////////////////
// global variables //
///////////////////////////////////
int step, mcs;
int rnd_x, rnd_y, rnd_z;
int copy_x, copy_y, copy_z;
int nb_x, nb_y, nb_z;
int sigma_max, initial_sigma_max;
int c, c_neighbor;
int delta_c, delta_c_neighbor;

int sigma[ZMAX][YMAX][XMAX];

double change_c_x = 0.0, change_c_y = 0.0, change_c_z = 0.0;
double change_cnei_x = 0.0, change_cnei_y = 0.0, change_cnei_z = 0.0;

FILE* gid0;

std::random_device seed_gen;
std::default_random_engine engine(seed_gen());
std::normal_distribution<double> random_axis2(0, 1);

#endif
