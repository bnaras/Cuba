/*
	common.c
		includes most of the modules
		this file is part of Cuhre
		last modified 2 Aug 13 11 th
*/


#include "ChiSquare.c"
#include "Rule.c"

/* The rules for more than 3 dimensions have 2^ndim points and some more,
   and their number is an int (n in Rule). */
enum { RULE_MAXDIM = 30 };

static inline bool BadDimension(cThis *t)
{
  if( t->ndim > MAXDIM || t->ndim > RULE_MAXDIM ) return true;
  return t->ndim < 1;
}

static inline bool BadComponent(cThis *t)
{
  if( t->ncomp > MAXCOMP ) return true;
  return t->ncomp < 1;
}

