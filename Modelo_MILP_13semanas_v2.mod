//_______________________________________________________________________________________________________________//
//																										   	     //
//										INDEXES			   		    								             //
//_______________________________________________________________________________________________________________//

// ---------- Index value ranges ----------

int nTempo		= 13;	range Tempo			= 1..nTempo;		// Number of weeks
int nINF  		= 5;	range INF 			= 1..nINF;		    // 5  = NPI level
int nUF 		= 27;	range UF			= 1..nUF;			// 27 = Federative Units (FU)
int nRecurso	= 3;	range Recurso	 	= 1..nRecurso;		// 3 = Doctors, ICU beds, Regular beds
						
//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//



//_______________________________________________________________________________________________________________//
//																								 		         //
//										PARAMETERS				    									         //
//_______________________________________________________________________________________________________________//

float Alpha[INF] = ...;

int P = ...;
int p[UF] = ...;

// Epidemiological parameters
float Beta = ...;
float Rho = ...;
float Mi = ...;
float Phi = ...;
float Gamma2 = ...;
float Gamma3 = ...;
float Lambda2 = ...;
float Lambda3 = ...;
float Theta = ...;
float Epsilon = ...;
int Tau = ...;
int m = ...;
int Inf_Max = ...;

// Parameters by FU
int b2[UF] = ...;
int b3[UF] = ...;

float Eta[Recurso][UF] = ...;

float I_inicio[UF] = ...; 		// Number of infected individuals at t=1
float C_inicio[UF] = ...; 		// Number of critical individuals at t=1
float H_inicio[UF] = ...; 		// Number of active doctors at t=1

float S_inicio[UF] = ...; 		// Number of susceptible individuals at t=1
float R_inicio[UF] = ...; 		// Number of recovered individuals at t=1
float M_inicio[UF] = ...; 		// Number of deaths at t=1

float V[UF][Tempo] = ...;
float Alpha_Max = ...;

// Parameters for Years of Life Lost
float AVP_epid[UF] = ...;
float AVP_econom[UF][INF] = ...;

// Rules for NPI exchanges
int w[INF] = [1, 2, 3, 4, 5];

//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//



//_______________________________________________________________________________________________________________//
//																								 		         //
//										DECISION VARIABLES		    									     //
//_______________________________________________________________________________________________________________//

////dvar float+ teste in 0..0.02;

// ---------- Primary ---------- 
// xkit
dvar boolean x [UF][INF][Tempo];


// ---------- Epidemic ---------- 
// Ikt
dvar float+ I [UF][Tempo]; 		// Number of infected

// Ckt
dvar float+ C [UF][Tempo]; 		// Number of critical individuals

// Hkt
dvar float+ H [UF][Tempo]; 		// Number of active doctors

// Skt
dvar float+ S [UF][Tempo]; 		// Number of susceptible individuals

// Rkt
dvar float+ R [UF][Tempo]; 		// Number of recovered individuals

// Mkt
dvar float+ M [UF][Tempo]; 		// Number of deaths


// ---------- Shortage ----------
// srkt
dvar float+ s [Recurso][UF][Tempo];

// z0kt
dvar boolean z0 [UF][Tempo];

// zrkt
dvar boolean z [Recurso][UF][Tempo];

// Q0kt
dvar float+ Q0 [UF][Tempo];

// Qrkt
dvar float+ Q [Recurso][UF][Tempo];


// ---------- Linearization of Quadratic Terms ---------- 
// Xkit
dvar float+ X [UF][INF][Tempo];

// Y0kt
dvar float+ Y0 [UF][Tempo];

// Yrkt
dvar float+ Y [Recurso][UF][Tempo];

// Urkt
dvar float+ U [Recurso][UF][Tempo];


// ---------- NPI Change ---------- 
// Wkit
dvar boolean W [UF][INF][Tempo];


// ---------- Auxiliary variables for printing results ---------- 

dvar float+ YLL_epidemico[UF];
dvar float+ YLL_economico[UF];
dvar float+ Novas_mortes[UF][Tempo];

//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//



//_______________________________________________________________________________________________________________//
//																								 		         //
//										EXPRESSIONS				    									         //
//_______________________________________________________________________________________________________________//

// (x) Infections
//dexpr float Infeccoes = sum (k in UF, i in INF, t in Tempo) Beta * X[k][i][t];

// (x) Deaths
//dexpr float Mortes = sum (k in UF, t in Tempo) ((1 - Lambda) * Gamma * (Q[2][k][t] + Q[3][k][t]) + s[2][k][t]);

// (1) AVP (epidemic)
//dexpr float AVP = sum (k in UF, t in Tempo) ( ((1 - Lambda2) * Gamma2 * Q[2][k][t] + (1 - Lambda3) * Gamma3 * Q[3][k][t] + s[2][k][t]) * AVP_epid[k] );

////// (1) AVP (epidemic + economic)
dexpr float AVP = sum (k in UF, t in Tempo) ( ((1 - Lambda2) * Gamma2 * Q[2][k][t] + (1 - Lambda3) * Gamma3 * Q[3][k][t] + s[2][k][t]) * AVP_epid[k] )
   + sum (k in UF, i in INF, t in Tempo) ( -AVP_econom[k][i] * x[k][i][t] );


//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//



//_______________________________________________________________________________________________________________//
//																								 		         //
//										OBJECTIVE FUNCTION				    									     //
//_______________________________________________________________________________________________________________//

minimize
  
//Infeccoes;

//Mortes;

AVP;

//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________// 
 
 
 
//_______________________________________________________________________________________________________________//
//																								 		         //
//										CONSTRAINTS				    									         //
//_______________________________________________________________________________________________________________//

subject to {


forall (k in UF) 				// Initial infections
  I[k][1] == I_inicio[k];

forall (k in UF) 				// Initial critics
  C[k][1] == C_inicio[k];
  
forall (k in UF) 				// Initial active doctors
  H[k][1] == H_inicio[k];

forall (k in UF) 				// Initial susceptible
  S[k][1] == S_inicio[k];

forall (k in UF) 				// Initial recovered
  R[k][1] == R_inicio[k];
  
forall (k in UF) 				// Initial deaths
  M[k][1] == M_inicio[k];


// (2)
forall (t in Tempo, k in UF)
  sum (i in INF) x[k][i][t] == 1;
  

// *********************
// Extra constraint to aid convergence (not necessary)
//forall (t in Tempo)
//  sum (k in UF, i in INF) x[k][i][t] == 27;
// *********************
  

// (3) Decreasing NPI severity levels
forall (t in Tempo, k in UF: 2 <= t <= nTempo)
  sum (i in INF) x[k][i][t-1] * w[i] >= sum (i in INF) x[k][i][t] * w[i];

    
// (4)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              
forall (t in Tempo, k in UF)
//  s[1][k][t] == (C[k][t] * z[1][k][t] / m) - (1 - Eta[1][k]) * H[k][t] * z[1][k][t];				//Linearizada
  s[1][k][t] == (Y[1][k][t] / m) - (1 - Eta[1][k]) * Y0[k][t];


// (5)
forall (t in Tempo, k in UF)
//  s[2][k][t] == Theta * C[k][t] * z[2][k][t] - (1 - Eta[2][k]) * b2[k] * z[2][k][t]; 				//Linearizada
  s[2][k][t] == Theta * Y[2][k][t] - (1 - Eta[2][k]) * b2[k] * z[2][k][t];

  
// (6)
forall (t in Tempo, k in UF)
//  s[3][k][t] == (1 - Theta) * C[k][t] * z[3][k][t] - (1- Eta[3][k]) * b3[k] * z[3][k][t];			//Linearizada
  s[3][k][t] == (1 - Theta) * Y[3][k][t] - (1 - Eta[3][k]) * b3[k] * z[3][k][t];

  
// (7)
forall (t in Tempo, k in UF)
//  Q[1][k][t] == (1 - Eta[1][k]) * H[k][t] * z[1][k][t] + (C[k][t] * (1 - z[1][k][t]) / m);		//Linearizada
  Q[1][k][t] == (1 - Eta[1][k]) * Y0[k][t] + ((C[k][t] - Y[1][k][t]) / m);


// (8)
forall (t in Tempo, k in UF)
  Q[1][k][t] <= (1 - Eta[1][k]) * H[k][t];


// (9)
forall (t in Tempo, k in UF)
  Q[1][k][t] <= C[k][t] / m;


// (10)
forall (t in Tempo, k in UF)
//  Q[2][k][t] == (1 - Eta[2][k]) * b2[k] * z[2][k][t] + Theta * C[k][t] * (1 - z[2][k][t]);		//Linearizada
  Q[2][k][t] == (1 - Eta[2][k]) * b2[k] * z[2][k][t] + Theta * (C[k][t] - Y[2][k][t]);


// (11)
forall (t in Tempo, k in UF)
  Q[2][k][t] <= (1 - Eta[2][k]) * b2[k];


// (12)
forall (t in Tempo, k in UF)
  Q[2][k][t] <= Theta * C[k][t];


// (13)
forall (t in Tempo, k in UF)
//  Q[3][k][t] == (1 - Eta[3][k]) * b3[k] * z[3][k][t] + (1 - Theta) * C[k][t] * (1 - z[3][k][t]);		//Linearizada
  Q[3][k][t] == (1 - Eta[3][k]) * b3[k] * z[3][k][t] + (1 - Theta) * (C[k][t] - Y[3][k][t]);


// (14)
forall (t in Tempo, k in UF)
  Q[3][k][t] <= (1 - Eta[3][k]) * b3[k];


// (15)
forall (t in Tempo, k in UF)
  Q[3][k][t] <= (1 - Theta) * C[k][t];


// (16)
forall (t in Tempo, k in UF)
//  Q0[k][t] == m * (s[1][k][t] - s[1][k][t] * z0[k][t]) + s[3][k][t] * z0[k][t]; 					//Linearizada
    Q0[k][t] == m * (s[1][k][t] - U[1][k][t]) + U[3][k][t];
  

// (17)
forall (t in Tempo, k in UF)
  Q0[k][t] >= m * s[1][k][t];


// (18)
forall (t in Tempo, k in UF)
  Q0[k][t] >= s[3][k][t];


// (19) Infections
forall (t in Tempo, k in UF: t < nTempo)
//  I[k][t+1] == I[k][t] + Beta * sum(i in INF) (1 - Alpha[i])*(1 - Rho * Epsilon) * x[k][i][t] * I[k][t] - Rho * Phi * I[k][t] - (1 - Rho) * Mi * I[k][t];	//Linearizada
  I[k][t+1] == I[k][t] + Beta * sum(i in INF) X[k][i][t] - Rho * Phi * I[k][t] - (1 - Rho) * Mi * I[k][t];


// (20) Critics
forall (t in Tempo, k in UF: t < nTempo)
//  C[k][t+1] == C[k][t] + Rho * Phi * I[k][t] - Lambda2 * Gamma2 * Q[2][k][t] - Lambda3 * Gamma3 * Q[3][k][t] - (1 - Lambda2) * Gamma2 * Q[2][k][t] - (1 - Lambda3) * Gamma3 * Q[3][k][t] + Gamma3 * Q0[k][t] - (1 - Gamma2) * s[2][k][t];	// Tem um erro no final dessa expressão
  C[k][t+1] == C[k][t] + Rho * Phi * I[k][t] - Lambda2 * Gamma2 * Q[2][k][t] - Lambda3 * Gamma3 * Q[3][k][t] - (1 - Lambda2) * Gamma2 * Q[2][k][t] - (1 - Lambda3) * Gamma3 * Q[3][k][t] + Gamma3 * Q0[k][t] - s[2][k][t] - Gamma3 * s[3][k][t];	//Acho que deveria ser assim, e o balanço de S+I+C+R+M=Pop fecha certinho


// (21) Active doctors

// (21a)
forall (t in Tempo, k in UF: t == 1)
  H[k][t+1] == H[k][t] - Beta * (Q[2][k][t] + Q[3][k][t]);

// (21b)
forall (t in Tempo, k in UF: 2 <= t < nTempo)
  H[k][t+1] == H[k][t] - Beta * (Q[2][k][t] + Q[3][k][t]) + (Beta * (Q[2][k][t-1] + Q[3][k][t-1]) * ((1 - Rho + Rho * (1-Theta) * Gamma3 * Lambda3 + Rho * Theta * Gamma2 * Lambda2) / Tau) );


// (22) Susceptible
forall (t in Tempo, k in UF: t < nTempo)
//  S[k][t+1] == S[k][t] - sum(i in INF) Beta * (1-Alpha[i]) * (1-Rho*Epsilon) * x[k][i][t] * I[k][t];				//Linearizada
  S[k][t+1] == S[k][t] - Beta * sum(i in INF) X[k][i][t];


// (23) Recovered
forall (t in Tempo, k in UF: t < nTempo)
  R[k][t+1] == R[k][t] + Lambda2 * Gamma2 * Q[2][k][t] + Lambda3 * Gamma3 * Q[3][k][t] +  (1-Rho) * Mi * I[k][t] - Gamma3 * Q0[k][t] + Gamma3 * s[3][k][t];


// (24) Deaths
forall (t in Tempo, k in UF: t < nTempo)
  M[k][t+1] == M[k][t] + (1 - Lambda2) * Gamma2 * Q[2][k][t] + (1 - Lambda3) * Gamma3 * Q[3][k][t] + s[2][k][t];



// ---------- Additional Constraints on the Linearization of Quadratic Terms ---------- 

// Xkit

// (26)
forall (i in INF, t in Tempo, k in UF)
  X[k][i][t] >= (1 - Alpha[i]) * (1 - Rho * Epsilon) * V[k][t] * x[k][i][t];

// (27)
forall (i in INF, t in Tempo, k in UF)
  X[k][i][t] <= Inf_Max * x[k][i][t];

// (28)
forall (i in INF, t in Tempo, k in UF)
  X[k][i][t] >= (1 - Alpha[i]) * (1 - Rho * Epsilon) * I[k][t] - Inf_Max * (1 - x[k][i][t]);

// (29)
forall (i in INF, t in Tempo, k in UF)
  X[k][i][t] <= (1 - Alpha[i]) * (1 - Rho * Epsilon) * (I[k][t] - V[k][t] * (1 - x[k][i][t]));



// Y0kt

// (30)
forall (t in Tempo, k in UF)
  Y0[k][t] >= 0;
  
// (31)
forall (t in Tempo, k in UF)
//  Y0[k][t] <= H[k][1] * z[1][k][t];
  Y0[k][t] <= H_inicio[k] * z[1][k][t]; 					
  
// (32)
forall (t in Tempo, k in UF)
//  Y0[k][t] >= H[k][t] - H[k][1] * (1 - z[1][k][t]);
  Y0[k][t] >= H[k][t] - H_inicio[k] * (1 - z[1][k][t]);
  
// (33)
forall (t in Tempo, k in UF)
  Y0[k][t] <= H[k][t];



// Yrkt

// (34)
forall (t in Tempo, k in UF, r in Recurso)
  Y[r][k][t] >= 0;
  
// (35)
forall (t in Tempo, k in UF, r in Recurso)
  Y[r][k][t] <= Rho * Inf_Max * z[r][k][t];
  
// (36)
forall (t in Tempo, k in UF, r in Recurso)
  Y[r][k][t] >= C[k][t] - Rho * Inf_Max * (1 - z[r][k][t]);

// (37)
forall (t in Tempo, k in UF, r in Recurso)
  Y[r][k][t] <= C[k][t];
  


// Urkt

// (38)
forall (t in Tempo, k in UF, r in Recurso: r != 2)
  U[r][k][t] >= 0;
  
// (39)
forall (t in Tempo, k in UF, r in Recurso: r != 2)
  U[r][k][t] <= Rho * Inf_Max * z0[k][t];

// (40)
forall (t in Tempo, k in UF, r in Recurso: r != 2)
  U[r][k][t] >= s[r][k][t] - Rho * Inf_Max * (1 - z0[k][t]);

// (41)
forall (t in Tempo, k in UF, r in Recurso: r != 2)
  U[r][k][t] <= s[r][k][t];



//// ---------------- SCENARIOS (OPTIONAL) ---------------- 
//
//// ---------- Scenario 1 ---------- 
//
//// Minimum time interval between changes in NPI levels
//
//// (42)
//forall (i in INF, t in Tempo, k in UF: 2 <= t)
//  x[k][i][t] + sum (j in INF: j != i) x[k][j][t-1] >= 2 * W[k][i][t];
//
//// (43)
//forall (i in INF, t in Tempo, k in UF: 2 <= t)
//  x[k][i][t] + sum (j in INF: j != i) x[k][j][t-1] - W[k][i][t] <= 1;
//
//// 2-week rule (selected INF must remain active for at least 2 weeks)
//
//// (45)
//forall (i in INF, t in Tempo, k in UF: t < nTempo)
//  x[k][i][t+1] >= W[k][i][t];
//
//// (46) Ensures there is no switch from week 1 to week 2 
//forall (i in INF, t in Tempo, k in UF: t==1)
//  x[k][i][t+1] == x[k][i][t];


// ---------- Scenario 2 ---------- 

// Do not exceed the capacity of regular or ICU beds by a certain percentage (85%)

// (47) ICU
forall (t in Tempo, k in UF)
  Theta * C[k][t] <= 0.85 * (1 - Eta[2][k]) * b2[k];

  
  

// ---------------- POST-PROCESSING ----------------

forall (k in UF, t in Tempo)
Novas_mortes[k][t] == (1 - Lambda2) * Gamma2 * Q[2][k][t] + (1 - Lambda3) * Gamma3 * Q[3][k][t] + s[2][k][t];
 
 
forall (k in UF)
YLL_epidemico[k] == sum (t in Tempo) (((1 - Lambda2) * Gamma2 * Q[2][k][t] + (1 - Lambda3) * Gamma3 * Q[3][k][t] + s[2][k][t]) * AVP_epid[k]);

forall (k in UF)
YLL_economico[k] == sum (i in INF, t in Tempo) (-AVP_econom[k][i] * x[k][i][t]);
 
}

// END OF MODEL
//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//




//_______________________________________________________________________________________________________________//
//																										   	     //
//										POST-PROCESSING  		    								             //
//_______________________________________________________________________________________________________________//


// Write a 3-dimensional array to Excel

// x kit
tuple someTuple {
int k;
int i;
int t;
int value;
};

{someTuple} someSet = {<k,i,t,x[k][i][t]> | k in UF, i in INF, t in Tempo};


// Q rkt
tuple someTuple2 {
int r;
int k;
int t;
float value;
};

{someTuple2} someSet2 = {<r,k,t,Q[r][k][t]> | r in Recurso, k in UF, t in Tempo};


// s rkt
tuple someTuple3 {
int r;
int k;
int t;
float value;
};

{someTuple3} someSet3 = {<r,k,t,s[r][k][t]> | r in Recurso, k in UF, t in Tempo};


//z rkt
tuple someTuple4 {
int r;
int k;
int t;
int value;
};

{someTuple4} someSet4 = {<r,k,t,z[r][k][t]> | r in Recurso, k in UF, t in Tempo};


//Xrkt
tuple someTuple5 {
int k;
int i;
int t;
float value;
};

{someTuple5} someSet5 = {<k,i,t,X[k][i][t]> | k in UF, i in INF, t in Tempo};


//Yrkt
tuple someTuple6 {
int r;
int k;
int t;
float value;
};

{someTuple6} someSet6 = {<r,k,t,Y[r][k][t]> | r in Recurso, k in UF, t in Tempo};


//Urkt
tuple someTuple7 {
int r;
int k;
int t;
float value;
};

{someTuple7} someSet7 = {<r,k,t,U[r][k][t]> | r in Recurso, k in UF, t in Tempo: r != 2};


// W kit
tuple someTuple8 {
int k;
int i;
int t;
int value;
};

{someTuple8} someSet8 = {<k,i,t,W[k][i][t]> | k in UF, i in INF, t in Tempo};


//_______________________________________________________________________________________________________________//
//_______________________________________________________________________________________________________________//

 
 