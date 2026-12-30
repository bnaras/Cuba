/*
	common.c
		includes most of the modules
		this file is part of Cuhre
		last modified 2 Aug 13 11 th
*/


#include "ChiSquare.c"
#include "Rule.c"

static inline bool BadDimension(cThis *t)
{
  if( t->ndim > MAXDIM ) return true;
  /* All points of a region are stored, 2^ndim and some more.  Refuse
     more than 2^31 coordinates and values, 17 GB, as their number is
     an int in the original. */
  if( ldexp(t->ndim + t->ncomp, t->ndim) > INT_MAX ) return true;
  return t->ndim < 1;
}

static inline bool BadComponent(cThis *t)
{
  if( t->ncomp > MAXCOMP ) return true;
  return t->ncomp < 1;
}

