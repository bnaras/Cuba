/*
	Iterate.c
		recursion over regions
		this file is part of Divonne
		last modified 12 Mar 15 th
*/


/* The region is divided at least once. Its parts are divided further only
   while the evaluations, with those that the main integration needs for the
   new regions, are not more than limit. */

static void Iterate(This *t, count iregion, cint depth, cint isamples,
  cnumber limit, Totals *totals)
{
  csize_t regionsize = RegionSize;
  ccount nregions = t->nregions;
  Region *parent, *region;
  typedef struct {
    real avg, err, spread, spreadsq;
  } Corr;
  Vector(Corr, corr, NCOMP);
  Corr *c, *C = corr + t->ncomp;
  Result *res;
  count ireg, mreg = iregion;
  count comp, maxsplit;
  int last, idest, isrc;

  region = RegionPtr(iregion);
  region->depth = depth;
  region->next = -iregion - 1;
  if( isamples < 0 ) Split(t, iregion);
  else {
    region->isamples = isamples;
    Explore(t, iregion);
  }

  ireg = iregion + RegionPtr(iregion)->next;

  do {
    region = RegionPtr(ireg);
    if( region->depth > 0 ) {
      --region->depth;
      if( t->neval + (real)(t->nregions - nregions)*t->samples[1].n > limit )
        region->depth = 0;	/* sample it, but do not divide it */
      Explore(t, ireg);
      region = RegionPtr(ireg);
    }
    if( region->depth < 0 ) mreg = IMax(mreg, ireg);
    ireg += region->next;
  } while( ireg > 0 );

  maxsplit = 1;
  for( ireg = mreg; ireg >= iregion; --ireg ) {
    parent = RegionPtr(ireg);
    maxsplit -= NegQ(parent->depth);
    if( parent->depth < 0 ) {
      count xreg;
      struct {
        count from, to;
      } todo[maxsplit], *tdmax = todo, *td;
      count nsplit = 0;
      real norm;

      FClear(corr);

      tdmax->from = ireg + parent->next;
      tdmax->to = tdmax->from - parent->depth;
      ++tdmax;
      for( td = todo; td < tdmax; ++td ) {
        for( xreg = td->from; xreg < td->to; ++xreg ) {
          Region *region = RegionPtr(xreg);
          if( region->depth < 0 ) {
            tdmax->from = xreg + region->next;
            tdmax->to = tdmax->from - region->depth;
            ++tdmax;
          }
          else {
            ++nsplit;
            for( res = RegionResult(region), c = corr; c < C; ++res, ++c ) {
              c->avg += res->avg;
              c->err += res->err;
              c->spread += Sq(res->spread);
            }
          }
        }
      }

      norm = 1./nsplit--;
      for( res = RegionResult(parent), c = corr; c < C; ++res, ++c ) {
        creal diff = fabsx(res->avg - c->avg)*norm;
        c->avg = diff*norm*nsplit;
        c->err = (c->err == 0) ? 1 : 1 + diff/c->err;
        c->spread = (c->spread == 0) ? 1 : 1 + diff/sqrtx(c->spread);
      }

      for( td = todo; td < tdmax; ++td )
        for( xreg = td->from; xreg < td->to; ++xreg ) {
          Region *region = RegionPtr(xreg);
          if( region->depth >= 0 ) {
            cnumber neff = t->samples[region->isamples].neff;
            for( res = RegionResult(region), c = corr; c < C; ++res, ++c ) {
              if( res->err > 0 ) res->err = res->err*c->err + c->avg;
              res->spread = res->spread*c->spread + c->avg*neff;
              c->spreadsq += Sq(res->spread);
            }
          }
        }
    }
  }

  if( totals )
    for( comp = 0; comp < t->ncomp; ++comp )
      totals[comp].spreadsq += corr[comp].spreadsq;

  for( last = -1, idest = isrc = iregion; iregion <= mreg; ++iregion ) {
    Region *region = RegionPtr(iregion);
    cint cur = NegQ(region->depth);
    switch( cur - last ) {
    case -1:
      memmove(RegionPtr(idest), RegionPtr(isrc),
        (iregion - isrc)*regionsize);
      idest += iregion - isrc;
      break;
    case 1:
      isrc = iregion;
    }
    last = cur;
  }

  memmove(RegionPtr(idest), RegionPtr(iregion),
    (t->nregions - iregion)*regionsize);
  t->nregions += idest - iregion;
}

