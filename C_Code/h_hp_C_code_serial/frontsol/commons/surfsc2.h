#ifndef SURFSC2_H
#define SURFSC2_H

// Frontal Solver Common Block
// ---------------------------
// This common is used to pass info between routines internal to SURFS

// Description of Variables
// ------------------------  
// Workspace manipulation variables
// --------------------------------- 
// BUFFER VARIABLES
// ---------------- 
// SURFS uses 3 buffers cut from a common workspace, into which the eliminated 
// equations are written. The length of these buffers is based on available
// workspace. When the buffer fills, they are dumped to a scratch diskfile to
// make room for new equations. The buffers are also dumped, full or not, 
// for resolution, because one can't count on the workspace coming back unaltered 
// when resolution is to begin 

// The buffers are:
// U  : The eliminated LHS buffer
// L  : The additional eliminated LHS buffer for unsymmetric w/ resolution
// B  : The eliminated RHS buffer

int IB;       // Current pointer into the RHS buffer (B)
int IU;       // Current pointer into the LHS buffer (U)
int IL;       // Current pointer into the LHS buffer (L)
int IFB;      // Record counter for the RHS buffer (B) diskfile
int IFU;      // Record counter for the LHS buffer (U) diskfile
int IFL;      // Record counter for the LHS buffer (L) diskfile
int MBUF;     // All space which is left over is allocated for buffering equations
int MW;       // Total Temp space for front and individual elem temp storage
int MKF;      // Temp space required to hold the LHS equations for the max frontwidth
int MELEM;    // Temp space required to hold the maximum elem LHS + RHS, during assembly
int MFWR;     // Temp space required to hold the LHS & RHS equations for the max frontwidth
int MB;       // Temp space which is available for buffering rhs equations
int MDOF;     // Max number of DOF associated with any elem
int MLDEST;   // Max number of DESTVECS associated with any elem
int NRHSF;    // This is simply a copy of NRHS (from SURFSC1.BLK)
int NFN;      // Total number of destination vectors in the model
int NFW;      // Number of DOF in the current front
int KFW;      // The length of the current front
int LFW;      // FINAL number of DOF in the last front
int NDOFM;    // Total number of DOF for this elem
int MFW;      // Maximum DOF in the front at any given time
int IDUMP;    // Flag indicating whether buffers have been dumped to diskfiles
int LENU;     // Length of the U buffer when it's all kept in core
int MBUFSV[2][2]; // Save the value of MBUF & MW to check against during resolution

#endif // SURFSC2_H