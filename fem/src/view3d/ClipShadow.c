/*****************************************************************************
 *
 *  Elmer, A Finite Element Software for Multiphysical Problems
 *
 *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library (in file ../LGPL-2.1); if not, write
 *  to the Free Software Foundation, Inc., 51 Franklin Street,
 *  Fifth Floor, Boston, MA  02110-1301  USA
 *
 *****************************************************************************/
/******************************************************************************
 *
 *                     Author:       Juha Ruokolainen
 *
 *                    Address: CSC - IT Center for Science Ltd.
 *                                Keilaranta 14, P.O. BOX 405
 *                              EMail: Juha.Ruokolainen@csc.fi
 *
 *****************************************************************************/

#include <ViewFactors.h>

/*******************************************************************************

Visibility by clipping, in place of ray casting.

Occlusion is not a property of a patch pair: the blocked part of the target
is different for every point of the source, which is what a penumbra is.  So
the visible part is resolved per source integration point x:

    F(A->B) = 1/A_A  Int_A [ Int_{visible part of B seen from x} ... dA ] dA

The inner integral is the exact contour formula of ContourInteg.c, and the
visible part is found by removing shadows:

    pieces = { B }
    for each candidate occluder o:
        w      = shadow wedge of o seen from x
        pieces = union over p in pieces of ( p \ w )
    result = sum over pieces of ContourPoly( piece )

The shadow of a convex occluder is the intersection of half spaces -- one per
occluder edge, spanned by that edge and x, plus the occluder's own plane to
keep only what is beyond it -- and a convex region minus an intersection of
half spaces is a handful of convex pieces.  So no general polygon boolean is
needed and no hole is ever represented: the contour formula is additive over
the fragments, so a ring of pieces around a hole gives the right answer
without anyone naming the hole.  Sliver fragments are harmless for the same
reason, they contribute nothing and disappear, which is the main robustness
argument for doing it this way rather than with a boolean library.

Note that the shadow is *not* built by projecting the occluder onto the plane
of B.  That form needs a division by the distance between the occluder and
the plane through x parallel to B, which blows up for an occluder touching
that plane -- and in a real mesh the source patch's own neighbours sit exactly
there, so their shadows come out infinite and wipe the target out.  The wedge
of half spaces has no such division and no near plane special case.

Compared with the ray cast, which scales the *unoccluded* kernel by the
fraction of rays that got through, this weights each surviving piece by its
own cos cos / r^2.  The two differ by a few percent whenever the blocked part
of the target has a different kernel from the visible part, which is exactly
what a blocker sitting in the middle of the shaft does.

Juha Ruokolainen/CSC

*******************************************************************************/

#define CL_EPS     1.0e-30
#define CL_AREPS   1.0e-14     /* relative to the area of the target */
#define CL_MAXW    (CL_MAXV+1)

/*
 * A shadow: the region { p : N_i.p >= D_i for every i }.
 */
typedef struct
{
    int    n;
    double N[CL_MAXW][3];
    double D[CL_MAXW];
    double AMin;            /* ignore the pieces smaller than this */
} Wedge_t;

static inline double PlaneDist( double *N, double D, double *V )
{
    return N[0]*V[0] + N[1]*V[1] + N[2]*V[2] - D;
}

static inline void CopyPoly( ClipPoly_t *To, ClipPoly_t *From )
{
    To->n = From->n;
    memcpy( To->V,From->V,From->n*sizeof(From->V[0]) );
}

/*
 * Where a convex polygon is with respect to the half space { N.p >= D }:
 * 1 inside, -1 outside, 0 cut by the plane.  A polygon lying in the plane is
 * inside; the case where that would be wrong, an occluder coplanar with the
 * target, never gets here, see CannotBlock in ShaftCull.c.
 */
static inline int Classify( double (*V)[3], int n, double *N, double D )
{
    double d,dmin = 1.0e30,dmax = -1.0e30,tol;
    int i;

    for( i=0; i<n; i++ )
    {
        d = N[0]*V[i][0] + N[1]*V[i][1] + N[2]*V[i][2];
        if ( d < dmin ) dmin = d;
        if ( d > dmax ) dmax = d;
    }
    tol = 1.0e-12*( MAX(ABS(dmin),ABS(dmax)) + ABS(D) ) + CL_EPS;

    if ( dmin-D >= -tol ) return  1;
    if ( dmax-D <=  tol ) return -1;
    return 0;
}

/*
 * Split a convex polygon by a plane, to the part In front of it and the part
 * Out behind it.  Sutherland-Hodgman, so both stay convex.  Returns -1 rather
 * than truncating when the result would not fit: a piece gains a vertex per
 * half space it meets, so with many occluders it can outgrow the buffer, and
 * silently dropping vertices makes the fragment too big, which shows up as
 * shadow that never got subtracted.
 */
static int SplitPoly( ClipPoly_t *P, double *N, double D,
                        ClipPoly_t *In, ClipPoly_t *Out )
{
    double dc,dn,t,*a,*b,X[3];
    int i,k,m = 0,l = 0;

    b  = P->V[P->n-1];
    dc = PlaneDist( N,D,b );

    for( i=0; i<P->n; i++ )
    {
        if ( m+2 > CL_MAXV || l+2 > CL_MAXV ) return -1;

        a  = b; b = P->V[i];
        dn = PlaneDist( N,D,b );

        if ( (dc < 0.0 && dn > 0.0) || (dc > 0.0 && dn < 0.0) )
        {
            t = dc/(dc-dn);
            for( k=0; k<3; k++ ) X[k] = a[k] + t*(b[k]-a[k]);
            for( k=0; k<3; k++ ) In->V[m][k] = Out->V[l][k] = X[k];
            m++; l++;
        }
        if ( dn >= 0.0 ) { for( k=0; k<3; k++ ) In->V[m][k]  = b[k]; m++; }
        if ( dn <= 0.0 ) { for( k=0; k<3; k++ ) Out->V[l][k] = b[k]; l++; }
        dc = dn;
    }
    In->n = m; Out->n = l;
    return 0;
}

static double PolyArea( ClipPoly_t *P )
{
    double G[3];
    int i,j;

    if ( P->n < 3 ) return 0.0;

    G[0] = G[1] = G[2] = 0.0;
    for( i=0; i<P->n; i++ )
    {
        j = (i+1) % P->n;
        G[0] += P->V[i][1]*P->V[j][2] - P->V[i][2]*P->V[j][1];
        G[1] += P->V[i][2]*P->V[j][0] - P->V[i][0]*P->V[j][2];
        G[2] += P->V[i][0]*P->V[j][1] - P->V[i][1]*P->V[j][0];
    }
    return 0.5*sqrt( G[0]*G[0] + G[1]*G[1] + G[2]*G[2] );
}

/*
 * A shadow mesh element as a convex polygon.  Only the shape matters here:
 * a separate shadow mesh comes without normals, so ContourPrepare, which
 * compares the geometric normal to the given one, would refuse it.
 */
int OccluderPrepare( Geometry_t *G, Occluder_t *O )
{
    static const double QU[4] = { 0.0, 1.0, 1.0, 0.0 };
    static const double QV[4] = { 0.0, 0.0, 1.0, 1.0 };
    static const double TU[3] = { 0.0, 1.0, 0.0 };
    static const double TV[3] = { 0.0, 0.0, 1.0 };

    ContourTarget_t *T = &O->T;
    double L,d;
    int i,j,k;

    if      ( G->GeometryType == GEOMETRY_TRIANGLE ) T->NV = 3;
    else if ( G->GeometryType == GEOMETRY_BILINEAR ) T->NV = 4;
    else return FALSE;

    for( k=0; k<3; k++ ) T->N[k] = O->C[k] = 0.0;

    for( i=0; i<T->NV; i++ )
      for( k=0; k<3; k++ )
      {
        T->V[i][k] = (T->NV == 3) ? FunctionValue( G,TU[i],TV[i],k )
                                  : FunctionValue( G,QU[i],QV[i],k );
        O->C[k] += T->V[i][k]/T->NV;
      }

    /* Newell normal; its length is twice the polygon area */
    for( i=0; i<T->NV; i++ )
    {
        j = (i+1) % T->NV;
        T->N[0] += T->V[i][1]*T->V[j][2] - T->V[i][2]*T->V[j][1];
        T->N[1] += T->V[i][2]*T->V[j][0] - T->V[i][0]*T->V[j][2];
        T->N[2] += T->V[i][0]*T->V[j][1] - T->V[i][1]*T->V[j][0];
    }
    L = sqrt( T->N[0]*T->N[0] + T->N[1]*T->N[1] + T->N[2]*T->N[2] );
    if ( L < CL_EPS ) return FALSE;
    for( k=0; k<3; k++ ) T->N[k] /= L;

    /* a warped quad has no single shadow plane */
    d = 0.0;
    for( k=0; k<3; k++ ) d += T->N[k]*(T->V[T->NV-1][k]-T->V[0][k]);
    if ( ABS(d) > 1.0e-6*sqrt(L) ) return FALSE;

    /* the edges, for the ray casting */
    O->D = 0.0;
    for( k=0; k<3; k++ ) O->D += T->N[k]*O->C[k];

    for( i=0; i<T->NV; i++ )
    {
        double *a = T->V[i], *b = T->V[(i+1) % T->NV], e[3], s;

        for( k=0; k<3; k++ ) e[k] = b[k]-a[k];
        O->E[i][0] = T->N[1]*e[2] - T->N[2]*e[1];
        O->E[i][1] = T->N[2]*e[0] - T->N[0]*e[2];
        O->E[i][2] = T->N[0]*e[1] - T->N[1]*e[0];
        O->F[i] = O->E[i][0]*a[0] + O->E[i][1]*a[1] + O->E[i][2]*a[2];

        /* everything here assumes a convex polygon */
        for( j=0; j<T->NV; j++ )
        {
            s = -O->F[i];
            for( k=0; k<3; k++ ) s += O->E[i][k]*T->V[j][k];
            if ( s < -1.0e-6*L ) return FALSE;
        }
    }
    return TRUE;
}

/*
 * The shadow wedge of a convex occluder seen from x: one half space per
 * occluder edge, spanned by that edge and x, plus the occluder's own plane
 * oriented away from x so that only what lies beyond the occluder is in
 * shadow.
 *
 * Every plane is compared to the target polygon as soon as it is known, since
 * most of the occluders miss it.  Only the planes that cut the target are
 * stored: all the fragments are on the inner side of the others.
 *
 * Returns -1 when no part of the target is in the shadow, otherwise the number
 * of planes stored.  Zero means that the whole target is in the shadow.
 */
static int ShadowWedge( Occluder_t *Occ, ContourTarget_t *Tgt, double *X, Wedge_t *W )
{
    ContourTarget_t *T = &Occ->T;
    double a[3],b[3],n[3],D,s,L,fx;
    int i,k,side;

    W->n = 0;

    /* the occluder's own plane, oriented away from x */
    for( k=0; k<3; k++ ) a[k] = X[k]-T->V[0][k];
    fx = T->N[0]*a[0] + T->N[1]*a[1] + T->N[2]*a[2];

    /*
     * x in the occluder plane sees it edge on.  The test must be relative: all
     * the planes of the wedge then coincide, and rounding alone would decide
     * which half of the space is in the shadow.
     */
    if ( fx*fx <= 1.0e-20*( a[0]*a[0] + a[1]*a[1] + a[2]*a[2] ) + CL_EPS*CL_EPS ) return -1;
    s = (fx > 0.0) ? -1.0 : 1.0;

    for( k=0; k<3; k++ ) n[k] = s*T->N[k];
    D = n[0]*T->V[0][0] + n[1]*T->V[0][1] + n[2]*T->V[0][2];

    side = Classify( Tgt->V,Tgt->NV,n,D );
    if ( side < 0 ) return -1;
    if ( side == 0 )
    {
        for( k=0; k<3; k++ ) W->N[0][k] = n[k];
        W->D[0] = D;
        W->n = 1;
    }

    for( k=0; k<3; k++ ) b[k] = T->V[T->NV-1][k]-X[k];

    for( i=0; i<T->NV; i++ )
    {
        for( k=0; k<3; k++ ) { a[k] = b[k]; b[k] = T->V[i][k]-X[k]; }

        n[0] = a[1]*b[2] - a[2]*b[1];
        n[1] = a[2]*b[0] - a[0]*b[2];
        n[2] = a[0]*b[1] - a[1]*b[0];

        L = sqrt( n[0]*n[0] + n[1]*n[1] + n[2]*n[2] );
        if ( L < CL_EPS ) return -1;              /* x colinear with an edge */

        /* the centroid tells which side of the edge plane is shadowed */
        s = n[0]*(Occ->C[0]-X[0]) + n[1]*(Occ->C[1]-X[1]) + n[2]*(Occ->C[2]-X[2]);
        if ( ABS(s) < CL_EPS*L ) return -1;       /* degenerate occluder */
        L = (s < 0.0) ? -1.0/L : 1.0/L;
        for( k=0; k<3; k++ ) n[k] *= L;
        D = n[0]*X[0] + n[1]*X[1] + n[2]*X[2];

        side = Classify( Tgt->V,Tgt->NV,n,D );
        if ( side < 0 ) return -1;
        if ( side > 0 ) continue;

        for( k=0; k<3; k++ ) W->N[W->n][k] = n[k];
        W->D[W->n] = D;
        W->n++;
    }
    return W->n;
}

/* TRUE when no point of the polygon is inside the wedge, by a single plane. */
static int Outside( ClipPoly_t *P, Wedge_t *W )
{
    int i;
    for( i=0; i<W->n; i++ )
       if ( Classify( P->V,P->n,W->N[i],W->D[i] ) < 0 ) return TRUE;
    return FALSE;
}

/*
 * P minus the wedge, as disjoint convex pieces.  Appends to Out and returns
 * the new count, or -1 when Out would overflow.  The leftover, P inside the
 * wedge, is the shadowed part and is dropped.
 *
 * Classify before splitting.  Splitting blindly is wrong when the polygon lies
 * *in* the plane: every distance is then zero, both half spaces keep
 * everything, and the piece is emitted as visible while also staying behind to
 * be peeled again -- so it gets duplicated once per such plane.
 */
static int ConvexDifference( ClipPoly_t *P, Wedge_t *W,
                               ClipPoly_t *Out, int nout, int maxout )
{
    ClipPoly_t buf[2], *rest = P, *keep = &buf[0];
    int i,side;

    for( i=0; i<W->n; i++ )
    {
        side = Classify( rest->V,rest->n,W->N[i],W->D[i] );

        /* wholly on the shadowed side: nothing to emit, keep peeling */
        if ( side > 0 ) continue;

        if ( nout >= maxout ) return -1;

        /* wholly outside the shadow: what is left survives entire */
        if ( side < 0 )
        {
            CopyPoly( &Out[nout],rest );
            return nout+1;
        }

        /* genuinely cut by this plane: the outer part is visible */
        if ( SplitPoly( rest,W->N[i],W->D[i],keep,&Out[nout] ) < 0 ) return -1;
        if ( Out[nout].n >= 3 && PolyArea(&Out[nout]) > W->AMin ) nout++;

        rest = keep;
        keep = (rest == &buf[0]) ? &buf[1] : &buf[0];
        if ( rest->n < 3 ) break;
    }
    return nout;
}

/*
 * TRUE when a single candidate hides the patches A and B from each other
 * entirely.  It is enough to look from the corners of A: the segments between
 * two convex polygons cross the plane of the occluder inside the convex hull
 * of the crossings of the corner to corner segments.
 *
 * The candidate found is moved first in the list, as it is likely to hide also
 * the next thing asked about.
 */
int ClipBlocked( ContourTarget_t *A, ContourTarget_t *B, int *Cand, int nc )
{
    Wedge_t W;
    int c,i,j;

    for( c=0; c<nc; c++ )
    {
        if ( !RTOccluder[Cand[c]].Ok ) continue;

        for( i=0; i<A->NV; i++ )
           if ( ShadowWedge( &RTOccluder[Cand[c]],B,A->V[i],&W ) != 0 ) break;

        if ( i == A->NV )
        {
            j = Cand[c]; Cand[c] = Cand[0]; Cand[0] = j;
            return TRUE;
        }
    }
    return FALSE;
}

/*
 * Numerical counterpart of ContourPoly: the same integral,
 *
 *     Int cosA cosB / R^2 dA
 *
 * over one clipped fragment, by Gauss quadrature instead of Lambert's contour
 * formula.  A fragment is always convex -- ConvexDifference only ever emits
 * convex pieces -- so a fan from vertex 0 triangulates it validly, and the
 * existing triangle rule integrates each fan triangle.  The rule is the one
 * "Viewfactor Triangle Integration Points" selects.
 *
 * This is the fourth corner of the 2x2, and it exists as a cross check rather
 * than as a path anyone should prefer: it shares the clipped geometry with the
 * closed form exactly, so a disagreement between the two is in the inner
 * integration and cannot be in the shadowing.
 *
 * Note it does not clip the fragment to the front half space of dA the way
 * ContourPoly must.  Quadrature does not need it -- a point behind dA simply
 * has cosA <= 0 and drops out, exactly as in the unclipped Gauss path -- but
 * that also means the two differ at grazing incidence by the quadrature's own
 * error there, which is the largest part of what this comparison measures.
 */
static int PolyIntegNumeric( double (*V)[3], int nv, double *N,
      double FX, double FY, double FZ, double NFX, double NFY, double NFZ,
        double *Result )
{
    double F = 0.0;
    int i,j,k;

    *Result = 0.0;
    if ( nv < 3 ) return TRUE;

    /* cosB has a constant sign over a planar fragment, as in ContourPoly */
    if ( (FX-V[0][0])*N[0] + (FY-V[0][1])*N[1] + (FZ-V[0][2])*N[2] <= 0.0 )
        return TRUE;

    for( i=1; i<nv-1; i++ )
    {
        double E1[3],E2[3],CR[3],A2;

        for( k=0; k<3; k++ )
        {
            E1[k] = V[i][k]   - V[0][k];
            E2[k] = V[i+1][k] - V[0][k];
        }

        CR[0] = E1[1]*E2[2] - E1[2]*E2[1];
        CR[1] = E1[2]*E2[0] - E1[0]*E2[2];
        CR[2] = E1[0]*E2[1] - E1[1]*E2[0];

        /*
         * The magnitude of the cross product is twice the fan triangle's
         * area, which is the Jacobian of the map to the reference triangle.
         * The rule's weights sum to 1/2, so this is the same normalisation
         * the geometry routines use as 2*Area.
         */
        A2 = sqrt( CR[0]*CR[0] + CR[1]*CR[1] + CR[2]*CR[2] );
        if ( A2 <= 0.0 ) continue;

        for( j=0; j<N_Integ3; j++ )
        {
            double D[3],R,R2,cosA,cosB,U = U_Integ3[j],W = V_Integ3[j];

            for( k=0; k<3; k++ ) D[k] = V[0][k] + U*E1[k] + W*E2[k];
            D[0] -= FX; D[1] -= FY; D[2] -= FZ;

            R2 = D[0]*D[0] + D[1]*D[1] + D[2]*D[2];
            if ( R2 <= 0.0 ) continue;
            R = sqrt(R2);

            cosA = ( D[0]*NFX + D[1]*NFY + D[2]*NFZ ) / R;
            if ( cosA < 1.0e-8 ) continue;

            cosB = -( D[0]*N[0] + D[1]*N[1] + D[2]*N[2] ) / R;
            if ( cosB < 1.0e-8 ) continue;

            F += A2*cosA*cosB*S_Integ3[j] / R2;
        }
    }

    *Result = F;
    return TRUE;
}

/*
 * The kernel: view factor integrand from dA at X with unit normal NF to the
 * visible part of the prepared target, with the candidate occluders removed.
 * A candidate that hides the whole target is moved first in the list, for the
 * benefit of the next integration point.
 *
 * Returns FALSE when an occluder is not a planar polygon or the fragment count
 * runs away, and the caller must fall back to ray casting for the pair.
 */
int ClipVisible( ContourTarget_t *Tgt, int *Cand, int nc,
                   double *X, double *NF, double *Result )
{
    ClipPoly_t Buf[2][CL_MAXPIECE], *A = Buf[0], *B = Buf[1], *Tmp;
    Wedge_t W;
    double F,f;
    int na,nb,i,j,c;

    *Result = 0.0;

    /* a target facing away gives nothing, whatever is in between */
    f = 0.0;
    for( i=0; i<3; i++ ) f += Tgt->N[i]*(X[i]-Tgt->V[0][i]);
    if ( f <= 0.0 ) return TRUE;

    A[0].n = Tgt->NV;
    memcpy( A[0].V,Tgt->V,Tgt->NV*sizeof(Tgt->V[0]) );
    na = 1;
    W.AMin = CL_AREPS*PolyArea( &A[0] );

    for( c=0; c<nc; c++ )
    {
        if ( !RTOccluder[Cand[c]].Ok ) return FALSE;

        i = ShadowWedge( &RTOccluder[Cand[c]],Tgt,X,&W );
        if ( i < 0 ) continue;
        if ( i == 0 )                                 /* fully shadowed */
        {
            j = Cand[c]; Cand[c] = Cand[0]; Cand[0] = j;
            return TRUE;
        }

        /* most often the visible pieces are not touched at all */
        for( i=0; i<na; i++ ) if ( !Outside( &A[i],&W ) ) break;
        if ( i == na ) continue;

        nb = 0;
        for( j=0; j<na; j++ )
        {
            if ( j != i && ( j < i || Outside( &A[j],&W ) ) )
            {
                if ( nb >= CL_MAXPIECE ) return FALSE;
                CopyPoly( &B[nb++],&A[j] );
                continue;
            }
            nb = ConvexDifference( &A[j],&W,B,nb,CL_MAXPIECE );
            if ( nb < 0 ) return FALSE;
        }
        Tmp = A; A = B; B = Tmp;
        na = nb;

        if ( na == 0 ) return TRUE;                   /* fully shadowed */
    }

    /*
     * Integrate what survived.  Both branches see the identical fragments,
     * which is the whole point of keeping the numerical one: it separates an
     * error in the inner integral from an error in the shadowing.
     */
    F = 0.0;
    for( i=0; i<na; i++ )
    {
        if ( ClosedFormInteg )
        {
            if ( !ContourPoly( A[i].V,A[i].n,Tgt->N, X[0],X[1],X[2],
                                 NF[0],NF[1],NF[2], &f ) ) return FALSE;
        } else
        {
            if ( !PolyIntegNumeric( A[i].V,A[i].n,Tgt->N, X[0],X[1],X[2],
                                      NF[0],NF[1],NF[2], &f ) ) return FALSE;
        }
        F += f;
    }

    *Result = F;
    return TRUE;
}

