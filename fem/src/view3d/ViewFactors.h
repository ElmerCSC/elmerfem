/*****************************************************************************
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This library is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU Lesser General Public
! *  License as published by the Free Software Foundation; either
! *  version 2.1 of the License, or (at your option) any later version.
! *
! *  This library is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! *  Lesser General Public License for more details.
! *
! *  You should have received a copy of the GNU Lesser General Public
! *  License along with this library (in file ../LGPL-2.1); if not, write
! *  to the Free Software Foundation, Inc., 51 Franklin Street,
! *  Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
/******************************************************************************
 *
 *                     Author:       Juha Ruokolainen
 *
 *                    Address: CSC - IT Center for Science Ltd.
 *                                Keilaranta 14, P.O. BOX 405
 *                              EMail: Juha.Ruokolainen@csc.fi
 *
 *                       Date: 02 Jun 1997
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include "../../config.h"

double vrand();
void vrand_seed( uint64_t key );
void vrand_skip_rays( void );
uint64_t vrand_pair_key( int a, int b, int n );

#include <sys/types.h>

#ifdef MODULE_MAIN
#define EXT
#else
#define EXT extern
#endif

#ifndef MIN
#define MIN(x,y) ((x)>(y)?(y):(x))
#endif

#ifndef MAX
#define MAX(x,y) ((x)>(y)?(x):(y))
#endif

#define ABS(s) ((s)>0?(s):(-(s)))

#define TRUE  1
#define FALSE 0

#define MAX_GEOM_ELEM  8000
#define MAX_GEOM_NODES 8000
#define MAX_BOXES       512

double Fvalue_4node( double *,double, double );
double ElementOfArea_4node( double *,double *,double *,double, double );

EXT double *U_Integ1d,*S_Integ1d,*U_Integ,*V_Integ,*S_Integ;
EXT int N_Integ,N_Integ1d,N_Integ3;

EXT double ShapeFunctionMatrix[16][16],ShapeFunctionMatrix4[4][4],
           ShapeFunctionMatrix3[3][3], ShapeFunctionMatrix2[2][2];

EXT double *U_Integ3,*V_Integ3,*S_Integ3;

EXT double XMin,XMax,YMin,YMax,ZMin,ZMax;
EXT char str[512];

typedef double Matrix_t[3][3];

typedef struct
{
    double XMin,YMin,ZMin,XMax,YMax,ZMax;
} BBox_t;

typedef struct
{
    double x,y,z;
} Point_t;

typedef struct
{
    double Radius;
    Point_t CenterPoint;
} Sphere_t;

typedef struct
{
    /*
     * You can have a circle segment (area between RMin,RMax)
     */
    double RMin,RMax;

    /*
     * define the rotation axis by direction vector and a point in the axis.
     * the point MUST be the centerpoint of the circle.
     */
    Point_t Axis;
    Point_t CenterPoint;

    int IdentMatrix;
    Matrix_t RotationMatrix;
} Circle_t;

typedef struct
{
    double Radius,Length;

    /*
     * define the rotation axis by direction vector and a point in the axis.
     * the point MUST be the centerpoint of the cylinder.
     */
    Point_t Axis;
    Point_t CenterPoint;

    int IdentMatrix;
    Matrix_t RotationMatrix;
} Cylinder_t;

typedef struct
{
    /*
     * these define a quadratic equation r^2 = eqn[2]*z^2 + eqn[1]*z + eqn[0]
     */
    double RMin,RMax,ZMin,ZMax,REqn[3];

    /*
     * define the rotation axis by direction vector and a point in the axis
     */
    Point_t Axis;
    Point_t CenterPoint;

    int IdentMatrix;
    Matrix_t RotationMatrix;
} RotQuadric_t;

typedef struct
{
    int NumberOfSides;
    Point_t *Normals;
    Point_t *Vertices;
} Polygon_t;

typedef struct
{
    double  PolyFactors[6][16];
    double BezierFactors[6][16];
} BiCubic_t;

typedef struct
{
    double  PolyFactors[6][9];
    double BezierFactors[6][9];
} BiQuadratic_t;

typedef struct
{
    double  PolyFactors[6][4];
} BiLinear_t;

typedef struct
{
    double  PolyFactors[6][3];
} Triangle_t;

typedef struct
{
    double  PolyFactors[6][2];
} Linear_t;


#define MAX_GEOMETRY_TYPES   9

#define GEOMETRY_LINE        0
#define GEOMETRY_TRIANGLE    1
#define GEOMETRY_BILINEAR    2
#define GEOMETRY_BICUBIC     3
#define GEOMETRY_BIQUADRATIC 4
#define GEOMETRY_SPHERE      5
#define GEOMETRY_CYLINDER    6
#define GEOMETRY_CIRCLE      7
#define GEOMETRY_ROTQUADRIC  8

typedef struct GeometryList
{
    struct GeometryList *Next;

    double ViewFactor;
    struct Geometry *Entry;
} GeometryList_t;

#define GEOMETRY_FLAG_PLANE 1
#define GEOMETRY_FLAG_LEAF  2
#define GEOMETRY_FLAG_USED_INTEG 4

typedef struct Geometry
{
    int GeometryType;
    BBox_t BBox;

    union
    {
         Triangle_t *Triangle;
         BiQuadratic_t *BiQuadratic;
         BiLinear_t *BiLinear;
         Linear_t *Linear;
         BiCubic_t *BiCubic;
         Polygon_t *Polygon;
         Sphere_t *Sphere;
         Circle_t *Circle;
         Cylinder_t *Cylinder;
         RotQuadric_t *RotQuadric;
    } GeometryEntry;

    int Flags;
    int N;
    double Area,B,E,M;

    GeometryList_t *Link;
    struct Geometry *Left,*Right;
}  Geometry_t;

#define Triangle    GeometryEntry.Triangle
#define BiQuadratic GeometryEntry.BiQuadratic
#define BiLinear    GeometryEntry.BiLinear
#define Linear      GeometryEntry.Linear
#define BiCubic     GeometryEntry.BiCubic
#define Polygon     GeometryEntry.Polygon
#define Sphere      GeometryEntry.Sphere
#define Circle      GeometryEntry.Circle
#define Cylinder    GeometryEntry.Cylinder
#define RotQuadric  GeometryEntry.RotQuadric

typedef struct VolumeBounds
{
   struct VolumeBounds *Left,*Right;

   BBox_t BBox;
   int n;
   int *Elements;
} VolumeBounds_t;

EXT VolumeBounds_t *VolumeBounds;
EXT int NVolumeBounds,*VolumeTested;

EXT int NGeomElem,NElements;

EXT int (*RayHit[MAX_GEOMETRY_TYPES])(Geometry_t *,double,double,double,double,double,double,double);
EXT int RayHitGeometry(double,double,double,double,double,double );
void InitRayTracer(double);
void InitVolumeBounds( int,int,Geometry_t * );
void FreeVolumeBounds( void );

void GetMatrixToRotateVectorToZAxis(double x,double y,double z,Matrix_t Matrix,int *Ident);
void RotateVector(double *x,double *y,double *z,Matrix_t Matrix);
void CylinderNormal(double,double,double,double,double,double,Cylinder_t *,double *,double *,double *);

EXT Geometry_t *Geometry,*Elements,*RTElements;

void BiCubicMonomialToBezier(double *MonomialFactors,double *BezierFactors);
void BiCubicBezierToMonomial(double *MonomialFactors,double *BezierFactors);

#define BiCubicValue(u,v,N) \
         (((((N[15]*u+N[14])*u+N[13])*u+N[12])*v+((N[11]*u+N[10])*u+N[9])*u+N[8])*v+ \
                ((N[7]*u+N[6])*u+N[5])*u+N[4])*v+((N[3]*u+N[2])*u+N[1])*u+N[0]

#define BiCubicPartialU(u,v,N) \
     (((((3*N[15]*v+3*N[11])*v+3*N[7])*v+3*N[3])*u+((2*N[14]*v+2*N[10])*v+2*N[6])*v+ \
                     2*N[2])*u+((N[13]*v+N[9])*v+N[5])*v+N[1])

#define BiCubicPartialV(u,v,N) \
    (((((3*N[15]*u+3*N[14])*u+3*N[13])*u+3*N[12])*v+((2*N[11]*u+2*N[10])*u+2*N[9])*u+ \
                    2*N[8])*v+((N[7]*u+N[6])*u+N[5])*u+N[4])

double BiCubicEofA(double U,double V,double *X,double *Y,double *Z);
double BiCubicArea(Geometry_t *);
double BiCubicLength(Geometry_t *,int);
double BiCubicIntegrateDiffToArea(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);
void BiCubicSubdivide(Geometry_t *,int,int);
int BiCubicIsAPlane(double *,double *,double *);
struct ShaftList;   /* candidate blockers of a patch pair, see below */

void BiCubicComputeViewFactors(Geometry_t *GA,Geometry_t *GB,int Level,int,struct ShaftList * );

void BiQuadraticMonomialToBezier(double *MonomialFactors,double *BezierFactors);
void BiQuadraticBezierToMonomial(double *MonomialFactors,double *BezierFactors);

#define BiQuadraticValue(u,v,N) (((N[8]*u+N[7])*u+N[6])*v+(N[5]*u+N[4])*u+N[3])*v+(N[2]*u+N[1])*u+N[0]
#define BiQuadraticPartialU(u,v,N) ((2*N[8]*u+N[7])*v+(2*N[5]*u+N[4]))*v+2*N[2]*u+N[1]
#define BiQuadraticPartialV(u,v,N) ((2*N[8]*u+2*N[7])*u+2*N[6])*v+(N[5]*u+N[4])*u+N[3]

double BiQuadraticEofA(double U,double V,double *X,double *Y,double *Z);
double BiQuadraticArea(Geometry_t *);
double BiQuadraticLength(Geometry_t *,int);
double BiQuadraticIntegrateDiffToArea(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);
void BiQuadraticSubdivide(Geometry_t *,int,int);
int BiQuadraticIsAPlane(double *,double *,double *);
void BiQuadraticComputeViewFactors(Geometry_t *GA,Geometry_t *GB,int Level,int,struct ShaftList * );

#define BiLinearValue(u,v,N) ((N[3]*u+N[2])*v+N[1]*u+N[0])
#define BiLinearPartialU(u,v,N) (N[3]*v+N[1])
#define BiLinearPartialV(u,v,N) (N[3]*u+N[2])

double BiLinearEofA(double U,double V,double *X,double *Y,double *Z);
double BiLinearArea(Geometry_t *);
double BiLinearLength(Geometry_t *,int);
double BiLinearIntegrateDiffToArea(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);
void BiLinearSubdivide(Geometry_t *,int,int);
void BiLinearComputeViewFactors(Geometry_t *GA,Geometry_t *GB,int,int,struct ShaftList * );

#define TriangleValue(u,v,N) (N[2]*v+N[1]*u+N[0])
#define TrianglePartialU(u,v,N) (N[1])
#define TrianglePartialV(u,v,N) (N[2])

double TriangleEofA(double U,double V,double *X,double *Y,double *Z);
double TriangleArea(Geometry_t *);
double TriangleLength(Geometry_t *,int);
double TriangleIntegrateDiffToArea(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);
void TriangleSubdivide(Geometry_t *,int,int);
void TriangleComputeViewFactors(Geometry_t *GA,Geometry_t *GB,int,int,struct ShaftList * );

#define LinearValue(u,N) (N[1]*u+N[0])
#define LinearPartialU(u,N) (N[1])

double LinearEofA(double,double, double *,double *, double *);
double LinearArea(Geometry_t *);
double LinearLength(Geometry_t *,int);
double LinearIntegrateDiffToArea(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);
void LinearSubdivide(Geometry_t *,int,int);
void LinearComputeViewFactors(Geometry_t *GA,Geometry_t *GB,int,int,struct ShaftList * );
void LinearComputeRadiatorFactors(Geometry_t *GA,int,double, double, double, double, double, double, int );
void BiLinearComputeRadiatorFactors(Geometry_t *GA,int,double, double, double, double, double, double, int );
void TriangleComputeRadiatorFactors(Geometry_t *GA,int,double, double, double, double, double, double, int );

void elm_4node_quad_shape_functions(double B[4][4]);

static double FunctionValue( Geometry_t *Geom,double U,double V,int N )
{
	switch( Geom->GeometryType )
    {
  	   case GEOMETRY_LINE:
		   return LinearValue(U,Geom->Linear->PolyFactors[N]);

  	   case GEOMETRY_TRIANGLE:
		   return TriangleValue(U,V,Geom->Triangle->PolyFactors[N]);

  	   case GEOMETRY_BILINEAR:
		   return BiLinearValue(U,V,Geom->BiLinear->PolyFactors[N]);

  	   case GEOMETRY_BICUBIC:
		   return BiCubicValue(U,V,Geom->BiCubic->PolyFactors[N]);

  	   case GEOMETRY_BIQUADRATIC:
		   return BiQuadraticValue(U,V,Geom->BiQuadratic->PolyFactors[N]);

   }

   return 0.0;
}

EXT double (*AreaCompute[MAX_GEOMETRY_TYPES])(Geometry_t *);
EXT void (*ViewFactorCompute[MAX_GEOMETRY_TYPES])(Geometry_t *,Geometry_t *,int, int, struct ShaftList *);
EXT void (*RadiatorFactorsCompute[MAX_GEOMETRY_TYPES])(Geometry_t *,int,double,double,double,double,double,double,int);
EXT void (*Subdivide[MAX_GEOMETRY_TYPES])(Geometry_t *,int,int);
EXT double (*IntegrateDiffToArea[MAX_GEOMETRY_TYPES])(Geometry_t *,Cylinder_t *,double,double,double,double,double,double);

void OutputGeometry( Geometry_t *,int );
void LinearSolveGaussSeidel( Geometry_t *,int,double *);

EXT double AreaEPS,FactorEPS,RayEPS;
EXT int hits, Nrays;

/*
 * Optional scale free replacement of the absolute area criterion.  With
 * RelAreaEPS > 0 a patch counts as small when (size/distance)^2 < RelAreaEPS,
 * size being sqrt(area) of a surface patch or the length of a line segment
 * and distance the one between the centroids of the pair.  Patches that
 * touch never satisfy that, so MaxSubLevel bounds the number of bisections
 * of an original element instead; the pieces left there are integrated
 * with the usual rule.
 */
EXT double RelAreaEPS;
EXT int MaxSubLevel;

static inline int PatchSmall( Geometry_t *G, int Level, double R2, double Frac )
{
    double S;

    /* Bisection of a regular mesh often gives exactly the tolerance.  Accept
     * also these, otherwise rounding decides, and the factors depend on the
     * compiler and on the last digits of the coordinates. */
    Frac *= 1.0 + 1.0e-9;

    if ( RelAreaEPS <= 0.0 ) return G->Area < Frac*AreaEPS;
    if ( Level >= MaxSubLevel ) return 1;

    S = G->Area;
    if ( G->GeometryType == GEOMETRY_LINE ) S *= S;
    return S < Frac*RelAreaEPS*R2;
}

/*
 * The factor criterion samples the point to area factor at a centroid only,
 * which says nothing about the rest of a patch that is large against its
 * distance to the other one: two facets across a thin gap barely see each
 * other from their centroids, yet strongly near their common edge.  So in
 * the relative mode the factor shortcut is only trusted for a pair that is
 * well separated, i.e. (size_A+size_B)^2 < distance^2.
 */
static inline int PairSeparated( Geometry_t *GA, Geometry_t *GB, double R2 )
{
    double SA = GA->Area, SB = GB->Area;

    if ( GA->GeometryType != GEOMETRY_LINE ) SA = sqrt(SA);
    if ( GB->GeometryType != GEOMETRY_LINE ) SB = sqrt(SB);
    return (SA+SB)*(SA+SB) < R2;
}

/* squared distance from a point to the centroid of a patch */
static inline double PatchDist2( Geometry_t *G, double X, double Y, double Z )
{
    double U = 0.5, V = 0.5, D, R2 = 0.0;
    double P[3];
    int k;

    if ( G->GeometryType == GEOMETRY_LINE ) V = 0.0;
    if ( G->GeometryType == GEOMETRY_TRIANGLE ) U = V = 1.0/3.0;

    P[0] = X; P[1] = Y; P[2] = Z;
    for( k=0; k<3; k++ )
    {
        D = FunctionValue( G,U,V,k ) - P[k];
        R2 += D*D;
    }
    return R2;
}

/* squared distance between the centroids of two patches */
static inline double PairDist2( Geometry_t *GA, Geometry_t *GB )
{
    double U = 0.5, V = 0.5;

    if ( GA->GeometryType == GEOMETRY_LINE ) V = 0.0;
    if ( GA->GeometryType == GEOMETRY_TRIANGLE ) U = V = 1.0/3.0;

    return PatchDist2( GB, FunctionValue(GA,U,V,0),
             FunctionValue(GA,U,V,1), FunctionValue(GA,U,V,2) );
}

/*
 * Closed form ("contour formula") evaluation of the inner view factor
 * integral, in place of the Gauss quadrature.  See ContourInteg.c.
 *
 * The target patch is prepared once per element pair into a caller owned
 * ContourTarget_t and then evaluated once per source integration point.
 * The prepared form lives on the caller's stack: nothing is cached in
 * Geometry_t (which is copied per thread, so growing it would multiply the
 * per thread footprint) and nothing is keyed on node addresses (which are
 * recycled by FreeChilds after every row).
 */
typedef struct
{
    int    NV;              /* 3 or 4 corners                          */
    double V[4][3];         /* corner coordinates                      */
    double N[3];            /* unit normal, the geometric one          */
} ContourTarget_t;

EXT int ClosedFormInteg;

/* Diagnostics.  One padded slot pair per thread, so counting cannot put a
 * shared cache line in the middle of the element pair loop. */
#define CF_STRIDE 8
EXT long *ClosedFormCount;
EXT int   ClosedFormNThreads;

int  ContourPrepare( Geometry_t *, ContourTarget_t * );
int  ContourPoly( double (*)[3], int, double *,
                    double,double,double, double,double,double, double * );
int  ContourEvaluate( ContourTarget_t *, double,double,double,
                        double,double,double, double * );
void ContourCountInit( void );
void ContourCountSum( long *, long * );

/*
 * Shaft culling, see ShaftCull.c.  The shaft of a patch pair is the region
 * every ray between them has to pass through; anything outside it cannot
 * block the view.
 */
#define SH_MAXPLANE 24

typedef struct
{
    BBox_t BBox;            /* combined box of the two patches          */
    double N[SH_MAXPLANE][3],D[SH_MAXPLANE];   /* supporting hull planes */
    int    NP;
    double Tol;
    ContourTarget_t A,B;    /* the two patches, for the per element tests */
} Shaft_t;

EXT BBox_t *RTElementBBox;  /* per shadow element boxes, built once    */
EXT int     RTElementNof;

/* A shadow mesh element as a convex polygon.  Prepared once, read only
 * afterwards.  Ok is FALSE when the element is not a planar polygon. */
typedef struct
{
    int    Ok;
    ContourTarget_t T;
    double C[3];            /* centroid */
    double D;               /* the plane is N.p = D                       */
    double E[4][3],F[4];    /* inside is E_i.p >= F_i, one for every edge */
} Occluder_t;

EXT Occluder_t *RTOccluder;

struct ShaftList;

void ShaftInitBoxes( int, Geometry_t * );
int  ShaftInit( Shaft_t *, ContourTarget_t *, ContourTarget_t * );
int  ShaftCandidates( Shaft_t *, struct ShaftList *, int *, int );
int  ShaftPair( Geometry_t *, Geometry_t *, struct ShaftList *,
                    int *, ContourTarget_t *, ContourTarget_t * );
struct ShaftList *ShaftNarrow( Geometry_t *, Geometry_t *,
                    struct ShaftList *, struct ShaftList *, int * );
int  RayHitCandidates( int *, int, double,double,double, double,double,double );

/* Diagnostics for the shaft cull: how many pairs need no visibility work at
 * all, and how many candidate blockers the rest have.  Opt in, it costs a
 * tree walk per pair on top of the normal ray casting. */
#define SC_MAXCAND 256
#define SC_NBUCKET 9

/* The candidates of a patch pair.  The shaft of two subpatches is inside the
 * shaft of their parents, so the recursion hands the list down and only ever
 * filters it.  A NULL list means "not known", not "empty". */
typedef struct ShaftList
{
    int n;
    int List[SC_MAXCAND];
} ShaftList_t;

EXT int   ShaftRayCull;   /* cull the rays of a pair to its candidates:
                             0 never, 1 always, 2 when it seems to pay  */
EXT int   ShaftStats;
EXT long *ShaftCount;       /* SC_NBUCKET padded slots per thread      */
EXT int   ShaftNThreads;

/* Visibility by clipping, see ClipShadow.c.  CL_MAXV bounds one fragment;
 * a convex piece gains at most one vertex per half space it is clipped by. */
#define CL_MAXV     24
#define CL_MAXPIECE 64

typedef struct
{
    int    n;
    double V[CL_MAXV][3];
} ClipPoly_t;

EXT int ClipShadows;

int ClipVisible( ContourTarget_t *, int *, int, double *, double *, double * );
int ClipBlocked( ContourTarget_t *, ContourTarget_t *, int *, int );
int OccluderPrepare( Geometry_t *, Occluder_t * );

void ShaftCountInit( void );
void ShaftCountAdd( int );
void ShaftCountSum( long * );

typedef struct CRSRows
{
   struct CRSRows *Head;
   struct CRSRows *Next;
   int col;
   double value;
} CRSRows_t;

typedef struct CRSMatrix {
   int N;
   CRSRows_t *Rows;
} CRSMatrix_t;

EXT CRSMatrix_t CRSFactors;
