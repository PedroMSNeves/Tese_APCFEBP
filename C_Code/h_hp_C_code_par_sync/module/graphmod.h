#ifndef GRAPHMOD_H
#define GRAPHMOD_H

// Global variables
int *IGTRCU;  // Information on triangle sides, color, etc.
int *IGTRNO;  // Information about nodes numbers or small triangles
int *IGTR;    // Ordered list of triangles (back-to-front)
int *IGSTR;   // Information about color of small triangles

double *RGTR;  // Real storage place for points coordinates for graphics (in observer's system) for triangles vertices
double *RGTRZ; // Z-coordinates of triangles' mid-points

#endif // GRAPHMOD_H