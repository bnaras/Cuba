/*
	CSample.c
		the serial sampling routine
		for the C versions of the Cuba routines
		by Thomas Hahn
		last modified 30 Oct 20 th
*/


extern int cubaverb_;


static inline void DoSample(This *t, number n, creal *x, real *f
  VES_ONLY(, creal *w, ccount iter))
{
  cint core = -1;	/* passed to the integrand, there is only one process */
  number nvec;

  t->neval += n;
  for( nvec = t->nvec; n > 0; n -= nvec ) {
    nvec = IMin(n, nvec);
    if( t->integrand(&t->ndim, x, &t->ncomp, f, t->userdata, &nvec, &core
          VES_ONLY(, w, &iter)
          DIV_ONLY(, &t->phase)) == ABORT ) longjmp(t->abort, -99);
    VES_ONLY(w += nvec;)
    x += nvec*t->ndim;
    f += nvec*t->ncomp;
  }
}

/*********************************************************************/

#ifdef DIVONNE
static inline count SampleExtra(This *t, cBounds *b)
{
  number n = t->nextra;
  t->peakfinder(&t->ndim, b, &n, t->xextra, t->userdata);
  DoSample(t, n, t->xextra, t->fextra);
  return n;
}
#endif

#include "common.c"

#include "Integrate.c"

