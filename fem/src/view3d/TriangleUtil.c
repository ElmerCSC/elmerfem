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

#include <ViewFactors.h>

/*******************************************************************************

Utilities for triangle elements.

Juha Ruokolainen/CSC - 23 Aug 1995

*******************************************************************************/

extern double ShapeFunctionMatrix3[3][3];


/*******************************************************************************

Subdivide a triangle element to two parts in longer of the parameters.

23 Aug 1995

*******************************************************************************/
void TriangleSubdivide( Geometry_t *Geometry, int SubLev,int Where )
{
     Triangle_t *LeftTriangle, *RightTriangle;
     double X0,Y0,Z0,X1,Y1,Z1,X2,Y2,Z2,XN,YN,ZN,L1,L2,L3;

     int i,j;

#if 0
{
    volatile static int l=0;
    fprintf( stderr, "add new node (total: %d,level: %d,",2*l,SubLev );
    if ( Where ) fprintf( stderr, " from: Integrate\n" );
    else fprintf( stderr, "from: raytrace\n" );
    l++;
}
#endif


     Geometry->Left = (Geometry_t *)calloc(sizeof(Geometry_t),1);
     LeftTriangle = Geometry->Left->Triangle = (Triangle_t *)calloc(sizeof(Triangle_t),1);

     Geometry->Right = (Geometry_t *)calloc(sizeof(Geometry_t),1);
     RightTriangle = Geometry->Right->Triangle = (Triangle_t *)calloc(sizeof(Triangle_t),1);

     Geometry->Left->GeometryType = Geometry->Right->GeometryType = GEOMETRY_TRIANGLE;

     X0 = TriangleValue( 0.0,0.0,Geometry->Triangle->PolyFactors[0] );
     Y0 = TriangleValue( 0.0,0.0,Geometry->Triangle->PolyFactors[1] );
     Z0 = TriangleValue( 0.0,0.0,Geometry->Triangle->PolyFactors[2] );

     X1 = TriangleValue( 1.0,0.0,Geometry->Triangle->PolyFactors[0] );
     Y1 = TriangleValue( 1.0,0.0,Geometry->Triangle->PolyFactors[1] );
     Z1 = TriangleValue( 1.0,0.0,Geometry->Triangle->PolyFactors[2] );

     X2 = TriangleValue( 0.0,1.0,Geometry->Triangle->PolyFactors[0] );
     Y2 = TriangleValue( 0.0,1.0,Geometry->Triangle->PolyFactors[1] );
     Z2 = TriangleValue( 0.0,1.0,Geometry->Triangle->PolyFactors[2] );

     L1 = (X1-X0)*(X1-X0) + (Y1-Y0)*(Y1-Y0) + (Z1-Z0)*(Z1-Z0);
     L2 = (X2-X0)*(X2-X0) + (Y2-Y0)*(Y2-Y0) + (Z2-Z0)*(Z2-Z0);
     L3 = (X2-X1)*(X2-X1) + (Y2-Y1)*(Y2-Y1) + (Z2-Z1)*(Z2-Z1);

     if ( L1 > L2  && L1 > L3 )
     {
        XN = TriangleValue( 0.5,0.0,Geometry->Triangle->PolyFactors[0] );
        YN = TriangleValue( 0.5,0.0,Geometry->Triangle->PolyFactors[1] );
        ZN = TriangleValue( 0.5,0.0,Geometry->Triangle->PolyFactors[2] );

        LeftTriangle->PolyFactors[0][0]  = X0;
        LeftTriangle->PolyFactors[1][0]  = Y0;
        LeftTriangle->PolyFactors[2][0]  = Z0;

        LeftTriangle->PolyFactors[0][1]  = XN - X0;
        LeftTriangle->PolyFactors[1][1]  = YN - Y0;
        LeftTriangle->PolyFactors[2][1]  = ZN - Z0;

        LeftTriangle->PolyFactors[0][2]  = X2 - X0;
        LeftTriangle->PolyFactors[1][2]  = Y2 - Y0;
        LeftTriangle->PolyFactors[2][2]  = Z2 - Z0;

        RightTriangle->PolyFactors[0][0] = XN;
        RightTriangle->PolyFactors[1][0] = YN;
        RightTriangle->PolyFactors[2][0] = ZN;

        RightTriangle->PolyFactors[0][1] = X1 - XN;
        RightTriangle->PolyFactors[1][1] = Y1 - YN;
        RightTriangle->PolyFactors[2][1] = Z1 - ZN;

        RightTriangle->PolyFactors[0][2] = X2 - XN;
        RightTriangle->PolyFactors[1][2] = Y2 - YN;
        RightTriangle->PolyFactors[2][2] = Z2 - ZN;
     } else if ( L2 > L3 )
     {
        XN = TriangleValue( 0.0,0.5,Geometry->Triangle->PolyFactors[0] );
        YN = TriangleValue( 0.0,0.5,Geometry->Triangle->PolyFactors[1] );
        ZN = TriangleValue( 0.0,0.5,Geometry->Triangle->PolyFactors[2] );

        LeftTriangle->PolyFactors[0][0]  = X0;
        LeftTriangle->PolyFactors[1][0]  = Y0;
        LeftTriangle->PolyFactors[2][0]  = Z0;

        LeftTriangle->PolyFactors[0][1]  = X1 - X0;
        LeftTriangle->PolyFactors[1][1]  = Y1 - Y0;
        LeftTriangle->PolyFactors[2][1]  = Z1 - Z0;

        LeftTriangle->PolyFactors[0][2]  = XN - X0;
        LeftTriangle->PolyFactors[1][2]  = YN - Y0;
        LeftTriangle->PolyFactors[2][2]  = ZN - Z0;

        RightTriangle->PolyFactors[0][0] = XN;
        RightTriangle->PolyFactors[1][0] = YN;
        RightTriangle->PolyFactors[2][0] = ZN;

        RightTriangle->PolyFactors[0][1] = X1 - XN;
        RightTriangle->PolyFactors[1][1] = Y1 - YN;
        RightTriangle->PolyFactors[2][1] = Z1 - ZN;

        RightTriangle->PolyFactors[0][2] = X2 - XN;
        RightTriangle->PolyFactors[1][2] = Y2 - YN;
        RightTriangle->PolyFactors[2][2] = Z2 - ZN;
     } else
     {
        XN = TriangleValue( 0.5,0.5,Geometry->Triangle->PolyFactors[0] );
        YN = TriangleValue( 0.5,0.5,Geometry->Triangle->PolyFactors[1] );
        ZN = TriangleValue( 0.5,0.5,Geometry->Triangle->PolyFactors[2] );

        LeftTriangle->PolyFactors[0][0]  = X0;
        LeftTriangle->PolyFactors[1][0]  = Y0;
        LeftTriangle->PolyFactors[2][0]  = Z0;

        LeftTriangle->PolyFactors[0][1]  = X1 - X0;
        LeftTriangle->PolyFactors[1][1]  = Y1 - Y0;
        LeftTriangle->PolyFactors[2][1]  = Z1 - Z0;

        LeftTriangle->PolyFactors[0][2]  = XN - X0;
        LeftTriangle->PolyFactors[1][2]  = YN - Y0;
        LeftTriangle->PolyFactors[2][2]  = ZN - Z0;

        RightTriangle->PolyFactors[0][0] = X0;
        RightTriangle->PolyFactors[1][0] = Y0;
        RightTriangle->PolyFactors[2][0] = Z0;

        RightTriangle->PolyFactors[0][1] = XN - X0;
        RightTriangle->PolyFactors[1][1] = YN - Y0;
        RightTriangle->PolyFactors[2][1] = ZN - Z0;

        RightTriangle->PolyFactors[0][2] = X2 - X0;
        RightTriangle->PolyFactors[1][2] = Y2 - Y0;
        RightTriangle->PolyFactors[2][2] = Z2 - Z0;
     }

     for( i=0; i<3; i++ )
     for( j=0; j<3; j++ )
     {
        LeftTriangle->PolyFactors[i+3][j] = RightTriangle->PolyFactors[i+3][j] =
                 Geometry->Triangle->PolyFactors[i+3][j];
     }
}

/*******************************************************************************

Compute element of (iso)line for (bi)linear polynomial

23 Aug 1995

*******************************************************************************/
double TriangleEofL(double U,double V,double *X,double *Y,double *Z,int UnotV)
{
    double dXdU,dYdU,dZdU,dXdV,dYdV,dZdV,Auu,Auv,Avv,detA;

    int i;

    dXdU = TrianglePartialU(U,V,X);
    dXdV = TrianglePartialV(U,V,X);

    dYdU = TrianglePartialU(U,V,Y);
    dYdV = TrianglePartialV(U,V,Y);

    dZdU = TrianglePartialU(U,V,Z);
    dZdV = TrianglePartialV(U,V,Z);

    Auu = dXdU*dXdU + dYdU*dYdU + dZdU*dZdU; /* surface metric a    */
    Auv = dXdU*dXdV + dYdU*dYdV + dZdU*dZdV; /*                 ij  */
    Avv = dXdV*dXdV + dYdV*dYdV + dZdV*dZdV;

    if ( UnotV )
        return sqrt(Auu);
    else
        return sqrt(Avv);
}

/*******************************************************************************

Compute element of area for a triangle surface element.

23 Aug 1995

*******************************************************************************/
double TriangleEofA(double U,double V,double *X,double *Y,double *Z)
{
    double dXdU,dYdU,dZdU,dXdV,dYdV,dZdV,Auu,Auv,Avv,detA;

    int i;

    dXdU = TrianglePartialU(U,V,X);
    dXdV = TrianglePartialV(U,V,X);

    dYdU = TrianglePartialU(U,V,Y);
    dYdV = TrianglePartialV(U,V,Y);

    dZdU = TrianglePartialU(U,V,Z);
    dZdV = TrianglePartialV(U,V,Z);

    Auu = dXdU*dXdU + dYdU*dYdU + dZdU*dZdU; /* surface metric a    */
    Auv = dXdU*dXdV + dYdU*dYdV + dZdU*dZdV; /*                 ij  */
    Avv = dXdV*dXdV + dYdV*dYdV + dZdV*dZdV;

    detA = Auu*Avv - Auv*Auv;

    return sqrt(detA);
}

/*******************************************************************************

Compute isoline length of a triangle element in given parameter.

23 Aug 1995

*******************************************************************************/
double TriangleLength( Geometry_t *Geometry,int UnotV )
{
    double *X,*Y,*Z,EofL,Length;

    int i,j=0;

    X = Geometry->Triangle->PolyFactors[0];
    Y = Geometry->Triangle->PolyFactors[1];
    Z = Geometry->Triangle->PolyFactors[2];

    Length = 0.0;
    for( j=0; j<2; j++ )
    for( i=0; i<N_Integ1d; i++ )
    {
        if ( UnotV )
          EofL = TriangleEofL(U_Integ1d[i],(double)j,X,Y,Z,1);
        else
          EofL = TriangleEofL((double)j,U_Integ1d[i],X,Y,Z,0);

        Length += S_Integ1d[i]*EofL;
    }

    return Length;
}

/*******************************************************************************

Compute area of a triangle element.

23 Aug 1995

*******************************************************************************/
double TriangleArea( Geometry_t *Geometry )
{
    double *X,*Y,*Z,EofA,Area;

    int i;

    X = Geometry->Triangle->PolyFactors[0];
    Y = Geometry->Triangle->PolyFactors[1];
    Z = Geometry->Triangle->PolyFactors[2];

    Area = 0.0;
    for( i=0; i<N_Integ3; i++ )
    {
        EofA = TriangleEofA(U_Integ3[i],V_Integ3[i],X,Y,Z);
        Area += S_Integ3[i]*EofA;
    }

    return Area;
}

/*******************************************************************************

Compute differential area to area viewfactor for triangle surface elements by
direct numerical integration.

24 Aug 1995

*******************************************************************************/
double TriangleIntegrateDiffToArea( Geometry_t *GB, Cylinder_t *Cyl,
  double FX,double FY,double FZ,double NFX,double NFY,double NFZ)
{
    double DX,DY,DZ,NTX,NTY,NTZ,U,V;
    double F,R,Rs,cosA,cosB;

    double *BX  = GB->Triangle->PolyFactors[0];
    double *BY  = GB->Triangle->PolyFactors[1];
    double *BZ  = GB->Triangle->PolyFactors[2];

    double *NBX = GB->Triangle->PolyFactors[3];
    double *NBY = GB->Triangle->PolyFactors[4];
    double *NBZ = GB->Triangle->PolyFactors[5];

    int i,j;

    R = NFX*NFX + NFY*NFY + NFZ*NFZ;
    if ( !Cyl ) {
      if ( R != 0 ) {
         R = 1.0/sqrt(R);
         NFX *= R;
         NFY *= R;
         NFZ *= R;
      }
    }
    Rs = R;

    U = V = 1.0 / 3.0;
    NTX = TriangleValue(U,V,NBX);
    NTY = TriangleValue(U,V,NBY);
    NTZ = TriangleValue(U,V,NBZ);

    R = NTX*NTX + NTY*NTY + NTZ*NTZ;
    R = 1.0/sqrt(R);
    NTX *= R;
    NTY *= R;
    NTZ *= R;

    /*
     * Closed form inner integral.  One off path; the integration loops
     * prepare the target once and call ContourEvaluate directly.
     */
    if ( ClosedFormInteg && !Cyl && Rs != 0.0 )
    {
        ContourTarget_t CT;
        double CF;

        if ( ContourPrepare(GB,&CT) &&
               ContourEvaluate(&CT,FX,FY,FZ,NFX,NFY,NFZ,&CF) ) return CF;
    }

    F  = 0.0;
    cosA = 1;
    for( i=0; i<N_Integ3; i++ )
    {
       U = U_Integ3[i];
       V = V_Integ3[i];

       DX  = TriangleValue(U,V,BX) - FX;
       DY  = TriangleValue(U,V,BY) - FY;
       DZ  = TriangleValue(U,V,BZ) - FZ;
       R = sqrt(DX*DX + DY*DY + DZ*DZ);

       if ( Cyl ) {
         CylinderNormal(FX,FY,FZ,DX,DY,DZ,Cyl,&NFX,&NFY,&NFZ );
       }

       if ( Rs != 0 ) {
         cosA = (DX*NFX + DY*NFY + DZ*NFZ) / R;
         if ( cosA < 1.0e-8 ) continue;
       }

       cosB = (-DX*NTX - DY*NTY - DZ*NTZ) / R;
       if ( cosB < 1.0e-8 ) continue;

       F += 2*GB->Area*cosA*cosB*S_Integ3[i] / (R*R);
    }
    return F;
}

/*******************************************************************************

Compute area to area viewfactor for triangle surface elements by subdivision
and direct numerical integration when the differential viewfactors match given
magnitude criterion or areas of the elements are small enough. Blocking of the
view between the elements is resolved by ray tracing.

24 Aug 1995

*******************************************************************************/
void TriangleComputeViewFactors(Geometry_t *GA,Geometry_t *GB,
                   int LevelA,int LevelB,
                   struct ShaftList *Cands)
{
    double F,Fa,Fb,EA,PI=2*acos(0.0);
    double FX,FY,FZ,DX,DY,DZ,U,V,Hit,W;

    double *AX = GA->Triangle->PolyFactors[0];
    double *AY = GA->Triangle->PolyFactors[1];
    double *AZ = GA->Triangle->PolyFactors[2];

    double *NX = GA->Triangle->PolyFactors[3];
    double *NY = GA->Triangle->PolyFactors[4];
    double *NZ = GA->Triangle->PolyFactors[5];

    int i,j;

    if ( GA == GB ) return; /* Linear triangles can't see each other... */

    U = V  = 1.0/3.0;
    FX = TriangleValue( U,V,AX );
    FY = TriangleValue( U,V,AY );
    FZ = TriangleValue( U,V,AZ );

    DX = TriangleValue( U,V,NX );
    DY = TriangleValue( U,V,NY );
    DZ = TriangleValue( U,V,NZ );
    Fa = Fb = (*IntegrateDiffToArea[GB->GeometryType])(GB,NULL,FX,FY,FZ,DX,DY,DZ);

    if ( GA != GB )
    {
       U = V = 0.5;
       if ( GB->GeometryType == GEOMETRY_TRIANGLE ) U = V = 1.0/3.0;

       FX = FunctionValue( GB,U,V,0 );
       FY = FunctionValue( GB,U,V,1 );
       FZ = FunctionValue( GB,U,V,2 );

       DX = FunctionValue( GB,U,V,3 );
       DY = FunctionValue( GB,U,V,4 );
       DZ = FunctionValue( GB,U,V,5 );

       Fb = TriangleIntegrateDiffToArea( GA,NULL,FX,FY,FZ,DX,DY,DZ );
    }

    if ( Fa < 1.0E-10 && Fb < 1.0E-10 ) return;

    double R2 = RelAreaEPS > 0.0 ? PairDist2( GA,GB ) : 0.0;

    if ( RelAreaEPS > 0.0 && !PairSeparated(GA,GB,R2) )
    {
        /* the centroid samples are not to be trusted here, see PairSeparated:
           refuse the factor shortcut, and split the larger of the two */
        if ( Fa < FactorEPS && Fb < FactorEPS )
        {
            Fa = Fb = FactorEPS;
            if ( GB->Area > GA->Area ) Fa *= 2; else Fb *= 2;
        } else
        {
            if ( Fa < FactorEPS ) Fa = FactorEPS;
            if ( Fb < FactorEPS ) Fb = FactorEPS;
        }
    }

    if ( (Fa<FactorEPS || PatchSmall(GB,LevelB,R2,1.0)) && (Fb<FactorEPS || PatchSmall(GA,LevelA,R2,1.0)) )
    {
        GeometryList_t *Link;

        /*
         * The shaft of this pair: the candidate blockers.  Built once and
         * used by everything below -- the statistics, the clipping, and the
         * ray casting, whose rays can only ever meet these same candidates.
         */
        int Clipped = FALSE, HaveShaft = FALSE, nc = -1;
        int Cand[SC_MAXCAND];
        ContourTarget_t TA,TB;

        if ( (ShaftRayCull || ShaftStats || ClipShadows) && GA != GB )
        {
            nc = ShaftPair( GA,GB,Cands,Cand,&TA,&TB );
            HaveShaft = ( nc >= 0 );
        }

        if ( ShaftStats ) ShaftCountAdd( HaveShaft ? nc : -3 );

        /*
         * Visibility by clipping.  Falls through to the ray casting below
         * whenever it does not apply: a geometry without a polygon boundary,
         * a shaft with too many candidate blockers, or a fragment count that
         * runs away.
         */
        if ( ClipShadows && HaveShaft )
        {
            {
                /*
                 * Accept or subdivide on the same terms as the ray path: an
                 * unobstructed pair outright, a partly blocked one only when
                 * the factors are small.  The outer integral still has a kink
                 * across the penumbra edge, so that criterion still earns its
                 * keep even though the inner one is now exact.
                 */
                if ( nc > 0 && !((Fa<FactorEPS/2 || PatchSmall(GB,LevelB,R2,0.5)) &&
                                 (Fb<FactorEPS/2 || PatchSmall(GA,LevelA,R2,0.5))) )
                    goto subdivide;

                /* one blocker hides it all: a common case, and cheap to see */
                if ( ClipBlocked( &TA,&TB,Cand,nc ) ) return;

                F = 0.0;
                Clipped = TRUE;

                for( i=0; i<N_Integ3; i++ )
                {
                    double XP[3],NF[3],DR,DF;

                    U = U_Integ3[i];
                    V = V_Integ3[i];

                    XP[0] = TriangleValue(U,V,AX);
                    XP[1] = TriangleValue(U,V,AY);
                    XP[2] = TriangleValue(U,V,AZ);

                    NF[0] = TriangleValue(U,V,NX);
                    NF[1] = TriangleValue(U,V,NY);
                    NF[2] = TriangleValue(U,V,NZ);

                    DR = NF[0]*NF[0] + NF[1]*NF[1] + NF[2]*NF[2];
                    if ( DR <= 0.0 ) { Clipped = FALSE; break; }
                    DR = 1.0/sqrt(DR);
                    NF[0] *= DR; NF[1] *= DR; NF[2] *= DR;

                    if ( !ClipVisible(&TB,Cand,nc,XP,NF,&DF) )
                       { Clipped = FALSE; break; }

                    F += S_Integ3[i]*2*GA->Area*DF;
                }

                if ( Clipped )
                {
                    F /= PI;
                    if ( F <= 0.0 ) return;         /* fully shadowed */
                    goto store;
                }
            }
        }

        Hit = Nrays;
        if ( ShaftRayCull && HaveShaft && nc == 0 && !ShaftStats )
            vrand_skip_rays();                       /* nothing to hit */
        else for( i=0; i<Nrays; i++ )
        {
            U = vrand(); V=vrand();
            while( U+V>1.0 ) { U=1-U; V =1-V; }

            FX = TriangleValue(U,V,AX);
            FY = TriangleValue(U,V,AY);
            FZ = TriangleValue(U,V,AZ);

            /* the other end independently: tied to the first one the rays would
               sample only a part of the paths between the patches */
            U = vrand(); V = vrand();
            if ( GB->GeometryType == GEOMETRY_TRIANGLE )
              while( U+V>1.0 ) { U =1-U; V=1-V; }

            DX = FunctionValue(GB,U,V,0) - FX;
            DY = FunctionValue(GB,U,V,1) - FY;
            DZ = FunctionValue(GB,U,V,2) - FZ;

            /* the rays of this pair can only meet its own candidates */
            if ( !ShaftRayCull || !HaveShaft )
                Hit -= RayHitGeometry( FX,FY,FZ,DX,DY,DZ );
            else if ( nc > 0 )
                Hit -= RayHitCandidates( Cand,nc,FX,FY,FZ,DX,DY,DZ );
        }

        /* the cull claimed nothing could block: the rays must agree */
        if ( ShaftStats && HaveShaft && nc == 0 && Hit < Nrays ) ShaftCountAdd( -2 );

        if ( Hit == 0 ) return;

        if ( Hit == Nrays || ((Fa<FactorEPS/2 || PatchSmall(GB,LevelB,R2,0.5)) &&
                 (Fb<FactorEPS/2 || PatchSmall(GA,LevelA,R2,0.5)) ))
        {
            Hit /= Nrays;

            /* the target is the same for every source point, so prepare
               the closed form once here instead of inside the loop */
            ContourTarget_t CT;
            int UseCF = ClosedFormInteg && ContourPrepare( GB,&CT );

            F = 0.0;
            for( i=0; i<N_Integ3; i++ )
            {
                double DF, DR;

                U = U_Integ3[i];
                V = V_Integ3[i];

                FX = TriangleValue( U,V,AX );
                FY = TriangleValue( U,V,AY );
                FZ = TriangleValue( U,V,AZ );

                DX = TriangleValue( U,V,NX );
                DY = TriangleValue( U,V,NY );
                DZ = TriangleValue( U,V,NZ );

                if ( UseCF )
                {
                    DR = DX*DX + DY*DY + DZ*DZ;
                    if ( DR > 0.0 )
                    {
                        DR = 1.0/sqrt(DR);
                        ContourEvaluate( &CT,FX,FY,FZ,DX*DR,DY*DR,DZ*DR,&DF );
                    } else
                        DF = 0.0;
                } else
                    DF = (*IntegrateDiffToArea[GB->GeometryType])(GB,NULL,FX,FY,FZ,DX,DY,DZ);

                EA = 2*GA->Area;
                F += S_Integ3[i]*EA*DF;
            }

            F = Hit*F / PI;
store:
            Fb = F / GB->Area;
            Fa = F / GA->Area;

            Link = (GeometryList_t *)calloc(sizeof(GeometryList_t),1);
            Link->Next = GA->Link;
            GA->Link = Link;

            Link->Entry = GB;
            Link->ViewFactor = Fa;

            if ( GA != GB )
            {
                Link = (GeometryList_t *)calloc(sizeof(GeometryList_t),1);
                Link->Next = GB->Link;
                GB->Link = Link;

                Link->Entry = GA;
                Link->ViewFactor = Fb;
            }

            return;
        }
    }

subdivide:

    /* the subpatches can only be blocked by what may block their parents */
    ShaftList_t Own, *Sub = Cands;

    if ( GA != GB && (ClipShadows || ShaftRayCull) )
    {
        int Blocked;

        Sub = ShaftNarrow( GA,GB,Cands,&Own,&Blocked );
        if ( Blocked ) return;
    }

    if ( GA == GB )
    {
        if ( !GB->Left ) TriangleSubdivide( GB,LevelB,1 );

        if ( GB->Flags & GEOMETRY_FLAG_LEAF )
        {
            GB->Flags &= ~GEOMETRY_FLAG_LEAF;
            GB->Left->Flags  |= GEOMETRY_FLAG_LEAF;
            GB->Right->Flags |= GEOMETRY_FLAG_LEAF;

            if ( !GB->Left->Area )
            {
                GB->Left->Area  = TriangleArea(GB->Left);
                GB->Right->Area = TriangleArea(GB->Right);
            }
        }

        TriangleComputeViewFactors( GB->Left, GB->Left, LevelB+1,LevelB+1,Cands );
        TriangleComputeViewFactors( GB->Right,GB->Right,LevelB+1,LevelB+1,Cands );
        TriangleComputeViewFactors( GB->Left, GB->Right,LevelB+1,LevelB+1,Cands );
    }
    else if ( Fa > Fb )
    {
        if ( !GB->Left ) (*Subdivide[GB->GeometryType])( GB, LevelB,1 );

        if ( GB->Flags & GEOMETRY_FLAG_LEAF )
        {
            GB->Flags &= ~GEOMETRY_FLAG_LEAF;
            GB->Left->Flags  |= GEOMETRY_FLAG_LEAF;
            GB->Right->Flags |= GEOMETRY_FLAG_LEAF;

            if ( !GB->Left->Area )
            {
                GB->Left->Area  = (*AreaCompute[GB->GeometryType])(GB->Left);
                GB->Right->Area = (*AreaCompute[GB->GeometryType])(GB->Right);
            }
        }

        TriangleComputeViewFactors( GA,GB->Left,LevelA,LevelB+1,Sub );
        TriangleComputeViewFactors( GA,GB->Right,LevelA,LevelB+1,Sub );
    } else
    {
        if ( !GA->Left ) TriangleSubdivide( GA, LevelA,1 );

        if ( GA->Flags & GEOMETRY_FLAG_LEAF )
        {
            GA->Flags &= ~GEOMETRY_FLAG_LEAF;
            GA->Left->Flags  |= GEOMETRY_FLAG_LEAF;
            GA->Right->Flags |= GEOMETRY_FLAG_LEAF;

            if ( !GA->Left->Area )
            {
                GA->Left->Area  = TriangleArea(GA->Left);
                GA->Right->Area = TriangleArea(GA->Right);
            }
        }

        TriangleComputeViewFactors( GA->Left,GB,LevelA+1,LevelB,Sub );
        TriangleComputeViewFactors( GA->Right,GB,LevelA+1,LevelB,Sub );
    }
}




/*******************************************************************************

Compute  differential view factor for linear surface elements by subdivision
and direct numerical integration when the differential viewfactors match given
magnitude criterion or areas of the elements are small enough. Blocking of the
view between the elements is resolved by ray tracing.

24 Aug 1995

*******************************************************************************/
void
TriangleComputeRadiatorFactors (Geometry_t * GA, int LineFlag, double dx, double dy,
        double dz, double nx, double ny, double nz, int LevelA)
{
  double R, FX, FY, FZ, GX, GY, GZ, U, V, Hit;
  double F, Fa, Fb, EA, PI = 2 * acos (0.0), EPS=1e-12;

  double *X = GA->Triangle->PolyFactors[0];
  double *Y = GA->Triangle->PolyFactors[1];
  double *Z = GA->Triangle->PolyFactors[2];

  int i, j,k, Ident;

  Cylinder_t *Cyl=NULL, CylS;

  if (LevelA & 1)
    {
      Fa = 0;
      Fb = 0;
      goto subdivide;
    }

    R = nx*nx + ny*ny + nz*nz;
    if (LineFlag &&  R != 0) {
      R = sqrt(R);
      Cyl = &CylS;
      Cyl->Radius = R/25;
      Cyl->CenterPoint.x = (2*dx+nx)/2;
      Cyl->CenterPoint.y = (2*dy+ny)/2;
      Cyl->CenterPoint.z = (2*dz+nz)/2;
      GetMatrixToRotateVectorToZAxis(nx/R,ny/R,nz/R,Cyl->RotationMatrix,&Ident);

      Fa = 0;
      for( i=0; i<N_Integ1d; i++ )
      {
	 U = U_Integ1d[i];
         Fa += S_Integ1d[i]*TriangleIntegrateDiffToArea(GA,Cyl,dx+U*nx,dy+U*ny,dz+U*nz,nx,ny,nz);
      }
      Fb = Fa;
    } else {
       Fa = Fb =  TriangleIntegrateDiffToArea(GA,Cyl,dx,dy,dz,nx,ny,nz);
    }

    if ( Fa < 1.0e-10 ) return;

    double R2 = RelAreaEPS <= 0.0 ? 0.0 : LineFlag ?

        PatchDist2( GA,dx+nx/2,dy+ny/2,dz+nz/2 ) : PatchDist2( GA,dx,dy,dz );


    if ( Fa<FactorEPS || PatchSmall(GA,LevelA,R2,1.0) )
    {
       GeometryList_t *Link;

       Hit = Nrays;
       for( i=0; i<Nrays; i++ )
       {
          U = vrand();
          V = vrand();
          while( U+V>1.0 ) { U=1-U; V=1-V; }

          FX = TriangleValue(U,V,X);
          FY = TriangleValue(U,V,Y);
          FZ = TriangleValue(U,V,Z);

          GX = dx - FX;
          GY = dy - FY;
          GZ = dz - FZ;
          if ( Cyl ) {
            U = vrand();
            GX += U*nx;
            GY += U*ny;
            GZ += U*nz;
          }

           if ( RayHitGeometry( FX,FY,FZ,GX,GY,GZ ) ) Hit-=1.0;
        }

        if ( Hit == 0 ) return;

        if ( Hit == Nrays || Fa<FactorEPS/2 || PatchSmall(GA,LevelA,R2,0.5) )
        {
            F = Hit*Fa/(1.0*Nrays);
            /* All directions sum up to one: a point radiates evenly, a line
               in proportion to the sine of the angle to it. */
            Fa = Fb = F / GA->Area / (Cyl ? PI*PI : 4*PI);

            Link = (GeometryList_t *)calloc(sizeof(GeometryList_t),1);
            Link->Next = GA->Link;
            GA->Link = Link;

            Link->Entry = GA;
            Link->ViewFactor = Fa;

            return;
        }
    }

subdivide:

        if ( !GA->Left ) TriangleSubdivide( GA, LevelA,1 );

        if ( GA->Flags & GEOMETRY_FLAG_LEAF )
        {
            GA->Flags &= ~GEOMETRY_FLAG_LEAF;
            GA->Left->Flags  |= GEOMETRY_FLAG_LEAF;
            GA->Right->Flags |= GEOMETRY_FLAG_LEAF;

            if ( !GA->Left->Area )
            {
                GA->Left->Area  = TriangleArea(GA->Left);
                GA->Right->Area = TriangleArea(GA->Right);
            }
        }

        TriangleComputeRadiatorFactors( GA->Left,LineFlag,dx,dy,dz,nx,ny,nz,LevelA+1 );
        TriangleComputeRadiatorFactors( GA->Right,LineFlag,dx,dy,dz,nx,ny,nz,LevelA+1 );
}
