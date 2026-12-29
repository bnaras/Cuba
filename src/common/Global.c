/*
	Global.c
		set global vars
		by Thomas Hahn
		last modified 30 Oct 20 th
*/


#include "stddecl.h"


extern int cubaverb_;


Extern void SUFFIX(cubaverbose)(cint *verb)
{
  cubaverb_ = *verb;
}

