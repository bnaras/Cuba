/*
	Integrate.c
		integrate over the unit hypercube
		this file is part of Cuhre
		checkpointing by B. Chokoufe
		last modified 14 Mar 15 th
*/
#ifdef _R_INTERFACE
#include <R.h>
#endif

#define POOLSIZE 1024

typedef struct pool {
  struct pool *next;
#if REALSIZE > 8
  void *dummy; /* for alignment */
#endif
  char region[];
} Pool;

typedef struct {
  signature_t signature;
  count nregions, ncur;
  number neval;
  Totals totals[];
} State;

/* Set the totals to the sums over all regions. */

static void SumRegions(cThis *t, State *state, Pool *pool)
{
  csize_t regionsize = RegionSize;
  Totals *tot, *Tot = state->totals + t->ncomp;
  count ipool, npool;

  for( tot = state->totals; tot < Tot; ++tot )
    tot->lastavg = tot->lasterr = 0;

  for( npool = state->ncur; pool; npool = POOLSIZE, pool = pool->next )
    for( ipool = 0; ipool < npool; ++ipool ) {
      cResult *res = RegionResult(RegionPtr(pool, ipool));
      for( tot = state->totals; tot < Tot; ++res, ++tot ) {
        tot->lastavg += res->avg;
        tot->lasterr += res->err;
      }
    }

  for( tot = state->totals; tot < Tot; ++tot ) tot->toperr = tot->lasterr;
}

static int Integrate(This *t, real *integral, real *error, real *prob)
{
  StateDecl;
  csize_t statesize = sizeof(State) + NCOMP*sizeof(Totals);
  Sized(State, state, statesize);
  csize_t regionsize = RegionSize;
  csize_t poolsize = sizeof(Pool) + POOLSIZE*regionsize;
  Vector(Result, result, NCOMP);
  Vector(char, out, 128*NCOMP + 256);

  Totals *tot, *Tot = state->totals + t->ncomp;
  Result *res, *resL, *resR;
  Bounds *b, *B;
  /* cur changes after setjmp and is needed after longjmp, so it is volatile */
  Pool *volatile cur = NULL;
  Pool *pool;
  Region *region;
  count comp, ipool, npool;
  int fail;

  if( VERBOSE > 1 ) {
    char *oe = out;
    size_t avail = sizeof out;
    safe_sprintf(&oe, &avail, "Cuhre input parameters:\n"
      "  ndim " COUNT "\n  ncomp " COUNT "\n"
      ML_NOT("  nvec " NUMBER "\n")
      "  epsrel " REAL "\n  epsabs " REAL "\n"
      "  flags %d\n  mineval " NUMBER "\n  maxeval " NUMBER "\n"
      "  key " COUNT "\n"
      "  statefile \"%s\"",
      t->ndim, t->ncomp,
      ML_NOT(t->nvec,)
      SHOW(t->epsrel), SHOW(t->epsabs),
      t->flags, t->mineval, t->maxeval,
      t->key,
      t->statefile);
    Print(out);
  }

  t->neval = t->nregions = 0;

  if( BadComponent(t) ) return -2;
  if( BadDimension(t) ) return -1;

  RuleAlloc(t);
  t->mineval = IMax(t->mineval, t->rule.n + 1);
  /* unlike malloc, calloc notices if the number of bytes overflows */
  Die(t->frame = calloc(t->rule.n, SAMPLESIZE));

  if( (fail = setjmp(t->abort)) ) goto abort;

  StateSetup(t);

  if( StateReadTest(t) ) {
    StateReadOpen(t, fd) {
      Pool *volatile *last = &cur;
      count npools;
      if( read(fd, state, statesize) != statesize ||
          state->signature != StateSignature(t, 4) ) break;
      npools = (state->nregions - 1)/POOLSIZE + 1;
      if( st.st_size != statesize + npools*sizeof(Pool) +
                        state->nregions*regionsize ) break;
      t->neval = state->neval;
      t->nregions = state->nregions;
      for( npool = state->ncur; npools > 0; npool = POOLSIZE, --npools ) {
        MemAlloc(pool, poolsize);
        StateRead(fd, pool, sizeof(Pool) + npool*regionsize);
        pool->next = NULL;  /* the file has the address of an earlier run */
        *last = pool;
        last = &pool->next;
      }
    } StateReadClose(t, fd);
  }

  if( ini ) {
    MemAlloc(cur, poolsize);
    cur->next = NULL;
    state->ncur = t->nregions = 1;

    region = (Region *)cur->region;
    region->div = 0;
    for( B = (b = region->bounds) + t->ndim; b < B; ++b ) {
      b->lower = 0;
      b->upper = 1;
    }

    t->neval = 0;
    Sample(t, region);

    for( res = RegionResult(region), tot = state->totals;
         tot < Tot; ++res, ++tot ) {
      tot->avg = tot->lastavg = tot->guess = res->avg;
      tot->err = tot->lasterr = tot->toperr = res->err;
      tot->weightsum = 1/Max(Sq(res->err), NOTZERO);
      tot->avgsum = tot->weightsum*res->avg;
      tot->chisq = tot->chisqsum = tot->chisum = 0;
    }
  }

  /* main iteration loop */
  for( ; ; ) {
    count maxcomp, bisectdim;
    bool sum = false;
    real maxratio, maxerr;
    Region *regionL, *regionR;
    Bounds *bL, *bR;

    if( VERBOSE ) {
      char *oe = out;
      size_t avail = sizeof out;
      safe_sprintf(&oe, &avail, "\n"
		   "Iteration " COUNT ":  " NUMBER " integrand evaluations so far",
		   t->nregions, t->neval);
      for(tot = state->totals, comp = 0; tot < Tot; ++tot) {
	safe_sprintf(&oe, &avail, "\n[" COUNT "] "
		     REAL " +- " REAL "  \tchisq " REAL " (" COUNT " df)",
		     ++comp, SHOW(tot->avg), SHOW(tot->err),
		     SHOW(tot->chisq), t->nregions - 1);
      }
      Print(out);
    }

    maxratio = -INFTY;
    maxcomp = 0;
    for( tot = state->totals, comp = 0; tot < Tot; ++tot, ++comp ) {
      /* The tolerance can be 0. A component without an error has converged. */
      creal ratio = (tot->err == 0) ? 0 : tot->err/MaxErr(tot->avg);
      if( ratio > maxratio ) {
        maxratio = ratio;
        maxcomp = comp;
      }
    }

    if( maxratio <= 1 && t->neval >= t->mineval ) break;

    if( t->neval >= t->maxeval ) {
      fail = 1;
      break;
    }

    maxerr = -INFTY;
    regionL = (Region *)cur->region;
    npool = state->ncur;
    for( pool = cur; pool; npool = POOLSIZE, pool = pool->next )
      for( ipool = 0; ipool < npool; ++ipool ) {
        Region *region = RegionPtr(pool, ipool);
        creal err = RegionResult(region)[maxcomp].err;
        if( err > maxerr ) {
          maxerr = err;
          regionL = region;
        }
      }

    if( state->ncur == POOLSIZE ) {
      Pool *prev = cur;
      MemAlloc(cur, poolsize);
      cur->next = prev;
      state->ncur = 0;
    }
    regionR = RegionPtr(cur, state->ncur++);

    regionR->div = ++regionL->div;
    FCopy(result, RegionResult(regionL));
    XCopy(regionR->bounds, regionL->bounds);

    bisectdim = result[maxcomp].bisectdim;
    bL = &regionL->bounds[bisectdim];
    bR = &regionR->bounds[bisectdim];
    bL->upper = bR->lower = .5*(bL->upper + bL->lower);

    Sample(t, regionL);
    Sample(t, regionR);

    for( res = result,
         resL = RegionResult(regionL),
         resR = RegionResult(regionR),
         tot = state->totals;
         tot < Tot; ++res, ++resL, ++resR, ++tot ) {
      real diff, err;

      tot->lastavg += diff = resL->avg + resR->avg - res->avg;

      diff = fabsx(.25*diff);
      err = resL->err + resR->err;
      if( err > 0 ) {
        creal c = 1 + 2*diff/err;
        resL->err *= c;
        resR->err *= c;
      }
      resL->err += diff;
      resR->err += diff;
      tot->lasterr += resL->err + resR->err - res->err;

      tot->toperr = Max(tot->toperr, tot->lasterr);
      if( tot->lasterr < .1*tot->toperr ) sum = true;
    }

    /* The differences leave rounding errors in the totals. If the error has
       become much smaller, they can be larger than what is left, and the
       error could be negative. So the regions are then summed again. */
    if( sum ) SumRegions(t, state, cur);

    for( tot = state->totals; tot < Tot; ++tot ) {
      real w, avg, sigsq;

      tot->weightsum += w = 1/Max(Sq(tot->lasterr), NOTZERO);
      sigsq = 1/tot->weightsum;
      tot->avgsum += w*tot->lastavg;
      avg = sigsq*tot->avgsum;
      tot->chisum += w *= tot->lastavg - tot->guess;
      tot->chisqsum += w*tot->lastavg;
      tot->chisq = tot->chisqsum - avg*tot->chisum;

      if( LAST ) {
        tot->avg = tot->lastavg;
        tot->err = tot->lasterr;
      }
      else {
        tot->avg = avg;
        tot->err = sqrtx(sigsq);
      }
    }
    ++t->nregions;

    if( StateWriteTest(t) ) {
      StateWriteOpen(t, fd) {
        state->signature = StateSignature(t, 4);
        state->nregions = t->nregions;
        state->neval = t->neval;
        StateWrite(fd, state, statesize);
        npool = state->ncur;
        for( pool = cur; pool; npool = POOLSIZE, pool = pool->next )
          StateWrite(fd, pool, sizeof(Pool) + npool*regionsize);
      } StateWriteClose(t, fd);
    }
  }

  for( tot = state->totals, comp = 0; tot < Tot; ++tot, ++comp ) {
    integral[comp] = tot->avg;
    error[comp] = tot->err;
    prob[comp] = ChiSquare(tot->chisq, t->nregions - 1);
  }

#ifdef MLVERSION
  if( REGIONS ) {
    MLPutFunction(stdlink, "List", 2);
    MLPutFunction(stdlink, "List", t->nregions);

    npool = state->ncur;
    for( pool = cur; pool; npool = POOLSIZE, pool = pool->next )
      for( ipool = 0; ipool < npool; ++ipool ) {
        Region const *region = RegionPtr(pool, ipool);
        Result *Res;

        MLPutFunction(stdlink, "Cuba`Cuhre`region", 2);
        MLPutRealxList(stdlink, (real *)region->bounds, 2*t->ndim);

        MLPutFunction(stdlink, "List", t->ncomp);
        for( Res = (res = RegionResult(region)) + t->ncomp;
             res < Res; ++res ) {
          real r[] = {res->avg, res->err};
          MLPutRealxList(stdlink, r, Elements(r));
        }
      }
  }
#endif

abort:
  while( (pool = cur) ) {
    cur = cur->next;
    free(pool);
  }
  free(t->frame);
  RuleFree(t);

  StateRemove(t);

  return fail;
}

