#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* FIXME: 
   Check these declarations against the C/Fortran source code.
*/

/* .C calls */
extern void fit_fkml(int *method, double *l1, double *l2, double *l3, double *l4, double x[], int *n, double *penalty_value, double *t1, double *t2, double *l1_tl, double *l2_tl, int *valid_tl, double *out, double *p_to_inverse_eps);
extern void gl_fm5_distfunc(double *pa, double *pb, double *pc, double *pd, double *pe, double *pu1, double *pu2, double *pxacc, int *max_it, double *ecks, double *u, int *lengthofdata);
extern void gl_fmkl_distfunc(double *pa, double *pb, double *pc, double *pd, double *pu1, double *pu2, double *pxacc, int *max_it, double *ecks, double *u, int *lengthofdata);
extern void gl_rs_distfunc(double *pa, double *pb, double *pc, double *pd, double *px1, double *px2, double *pxacc, int *max_it, double *ecks, double *u, int *pl);
extern void gl_vsk_distfunc(double *pa, double *pb, double *pc, double *pd, double *pu1, double *pu2, double *pxacc, int *max_it, double *ecks, double *u, int *lengthofdata);

static const R_CMethodDef CEntries[] = {
    {"fit_fkml",         (DL_FUNC) &fit_fkml,         15},
    {"gl_fm5_distfunc",  (DL_FUNC) &gl_fm5_distfunc,  12},
    {"gl_fmkl_distfunc", (DL_FUNC) &gl_fmkl_distfunc, 11},
    {"gl_rs_distfunc",   (DL_FUNC) &gl_rs_distfunc,   11},
    {"gl_vsk_distfunc",  (DL_FUNC) &gl_vsk_distfunc,  11},
    {NULL, NULL, 0}
};

void R_init_gld(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}