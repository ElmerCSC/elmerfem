/*
 * The ray segment / surface element intersection of the view factor code,
 * called directly.
 *
 * Every element is tested
 *  - in three sizes, since the test must not depend on the unit of length: an
 *    absolute tolerance once made the rays pass through mm sized elements;
 *  - turned to face each of the coordinate axes, with rays that have one or
 *    two components exactly zero: a quadrilateral was once missed by every
 *    ray with DY = 0.  View factor runs hardly ever have such rays, which is
 *    why this is not left to them.
 *
 * The routine of the element type and the one for prepared planar polygons,
 * which the candidate lists use, are both tested.
 */
#include <ViewFactors.h>

/* the timer of the solver library, not needed here */
double realtime( void ) { return 0.0; }

static int nTests = 0, nFailed = 0;

/* corners P (nv of them, cyclic) to the monomial form used by the geometry */
static void MakeElement( Geometry_t *G, int nv, double P[4][3] )
{
    int k;

    memset( G,0,sizeof(Geometry_t) );
    if ( nv == 3 )
    {
        G->GeometryType = GEOMETRY_TRIANGLE;
        G->Triangle = (Triangle_t *)calloc( 1,sizeof(Triangle_t) );
        for( k=0; k<3; k++ )
        {
            G->Triangle->PolyFactors[k][0] = P[0][k];
            G->Triangle->PolyFactors[k][1] = P[1][k] - P[0][k];
            G->Triangle->PolyFactors[k][2] = P[2][k] - P[0][k];
        }
    } else
    {
        G->GeometryType = GEOMETRY_BILINEAR;
        G->BiLinear = (BiLinear_t *)calloc( 1,sizeof(BiLinear_t) );
        for( k=0; k<3; k++ )
        {
            G->BiLinear->PolyFactors[k][0] = P[0][k];
            G->BiLinear->PolyFactors[k][1] = P[1][k] - P[0][k];
            G->BiLinear->PolyFactors[k][2] = P[3][k] - P[0][k];
            G->BiLinear->PolyFactors[k][3] = P[0][k] - P[1][k] + P[2][k] - P[3][k];
        }
    }
}

/* the ray D that has the fraction T of it before the point Q */
static void Check( const char *Name, double Scale, int Axis, Geometry_t *G,
                     double *Q, double *D, double T, int Expected )
{
    double F[3];
    int k, Hit, Cand[1] = { 0 };

    for( k=0; k<3; k++ ) F[k] = Q[k] - T*D[k];

    Hit = (*RayHit[G->GeometryType])( G,F[0],F[1],F[2],D[0],D[1],D[2],
                  sqrt(D[0]*D[0]+D[1]*D[1]+D[2]*D[2]) ) != 0;
    nTests++;
    if ( Hit != Expected )
    {
        nFailed++;
        printf( "FAILED (element routine): %s, size %g, axis %d, ray %g %g %g: %s\n",
            Name,Scale,Axis,D[0],D[1],D[2],Hit ? "false hit" : "missed" );
    }

    Hit = RayHitCandidates( Cand,1,F[0],F[1],F[2],D[0],D[1],D[2] ) != 0;
    nTests++;
    if ( Hit != Expected )
    {
        nFailed++;
        printf( "FAILED (candidate list): %s, size %g, axis %d, ray %g %g %g: %s\n",
            Name,Scale,Axis,D[0],D[1],D[2],Hit ? "false hit" : "missed" );
    }
}

int main( void )
{
    static const char *Name[3] = { "triangle", "planar quad", "warped quad" };
    static const double Size[3] = { 1.0, 1.0e-3, 1.0e-5 };

    /* directions; the third component is along the normal of the element */
    static const double Dir[6][3] = { { 0.0,0.0,1.0 }, { 0.3,0.0,1.0 }, { 0.0,0.3,1.0 },
                  { -0.2,0.3,1.0 }, { 2.0,0.0,1.0 }, { 0.0,-2.0,1.0 } };

    double P[4][3],Q[3],R[3],D[3],u,v,z;
    Geometry_t G;
    int s,shape,axis,sgn,i,k,nv;

    /* local coordinates of the corners */
    static const double CU[4] = { 0.0,1.0,1.0,0.0 }, CV[4] = { 0.0,0.0,1.0,1.0 };

    InitRayTracer( 1.0e-3 );

    for( s=0; s<3; s++ )
    for( shape=0; shape<3; shape++ )
    for( axis=0; axis<3; axis++ )
    {
        double h = Size[s], warp = (shape == 2) ? 0.1 : 0.0;
        int a = (axis+1)%3, b = (axis+2)%3;

        nv = (shape == 0) ? 3 : 4;
        for( i=0; i<nv; i++ )
        {
            u = (shape == 0 && i == 2) ? 0.0 : CU[i];
            v = CV[i];
            P[i][a] = h*(0.7 + u);
            P[i][b] = h*(0.4 + v);
            P[i][axis] = h*(0.2 + warp*u*v);
        }
        MakeElement( &G,nv,P );

        RTElements = &G;
        ShaftInitBoxes( 1,&G );
        if ( RTOccluder[0].Ok != (shape != 2) )
        {
            printf( "FAILED: %s, size %g: planarity\n",Name[shape],h );
            nFailed++;
        }

        for( i=0; i<6; i++ )
        for( sgn=-1; sgn<=1; sgn+=2 )
        {
            D[a]    = sgn*3*h*Dir[i][0];
            D[b]    = sgn*3*h*Dir[i][1];
            D[axis] = sgn*3*h*Dir[i][2];

            /* a point inside the element */
            u = 0.3; v = 0.4; z = 0.2 + warp*u*v;
            Q[a] = h*(0.7+u); Q[b] = h*(0.4+v); Q[axis] = h*z;

            Check( Name[shape],h,axis,&G,Q,D,0.4,TRUE );
            Check( Name[shape],h,axis,&G,Q,D,1.5,FALSE );     /* too short    */
            Check( Name[shape],h,axis,&G,Q,D,-0.5,FALSE );    /* starts after */

            /* through the plane of the element, but beside it */
            for( k=0; k<3; k++ ) R[k] = Q[k];
            R[a] = h*(0.7+3.0);
            Check( Name[shape],h,axis,&G,R,D,0.4,FALSE );
            R[a] = Q[a]; R[b] = h*(0.4-2.0);
            Check( Name[shape],h,axis,&G,R,D,0.4,FALSE );
        }

        free( G.Linear );     /* any member */
    }

    /* line elements, for the 2D geometries */
    for( s=0; s<3; s++ )
    for( axis=0; axis<2; axis++ )
    {
        double h = Size[s];
        int a = 1-axis;

        memset( &G,0,sizeof(Geometry_t) );
        G.GeometryType = GEOMETRY_LINE;
        G.Linear = (Linear_t *)calloc( 1,sizeof(Linear_t) );
        G.Linear->PolyFactors[a][0]    = h*0.7;
        G.Linear->PolyFactors[a][1]    = h;
        G.Linear->PolyFactors[axis][0] = h*0.2;

        RTElements = &G;
        ShaftInitBoxes( 1,&G );

        for( i=0; i<6; i++ )
        for( sgn=-1; sgn<=1; sgn+=2 )
        {
            if ( Dir[i][1] != 0.0 ) continue;

            D[a]    = sgn*3*h*Dir[i][0];
            D[axis] = sgn*3*h*Dir[i][2];
            D[2]    = 0.0;

            Q[a] = h*(0.7+0.3); Q[axis] = h*0.2; Q[2] = 0.0;
            Check( "line",h,axis,&G,Q,D,0.4,TRUE );
            Check( "line",h,axis,&G,Q,D,1.5,FALSE );
            Check( "line",h,axis,&G,Q,D,-0.5,FALSE );

            Q[a] = h*(0.7+3.0);
            Check( "line",h,axis,&G,Q,D,0.4,FALSE );
        }

        free( G.Linear );
    }

    printf( "%d checks, %d failed\n",nTests,nFailed );
    return nFailed > 0;
}
