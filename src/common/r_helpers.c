#include <stdio.h>
#include <stdarg.h>
#include <stddef.h>
#include <R.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

int replace_file(const char *from, const char *to) {
  return MoveFileExA(from, to, MOVEFILE_REPLACE_EXISTING) ? 0 : -1;
}
#endif

/* The library calls this only if it cannot allocate memory, see Die in stddecl.h. */
void invoke_r_exit(void) {
    /* Parenthesized to silence the Rcpp Rf_error-scanner warning
       (RcppCore/Rcpp#1247). This jumps over the library and over the C++
       code that called it. So the memory of this integration and a few
       small R objects are not released. The library has no other way to
       report that it is out of memory. */
    (Rf_error)("The Cuba library cannot allocate enough memory");
}

/**
 * safe_sprintf:
 *   Append formatted data to a buffer, tracking the write pointer and
 *   available space. On error or truncation, calls Rf_error().
 *
 * @param poe    Pointer to current write pointer into your output buffer.
 * @param pavail Pointer to remaining space in your output buffer.
 * @param fmt    printf-style format string.
 * @param ...    Arguments matching fmt specifiers.
 */
void safe_sprintf(char **poe, size_t *pavail, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  int n = vsnprintf(*poe, *pavail, fmt, ap);
  va_end(ap);
  
  /* vsnprintf returns <0 on encoding error, or the number it WOULD
     have written if avail had been large enough. */
  if (n < 0 || (size_t)n >= *pavail) {
    /* Parenthesized; see note in invoke_r_exit above. */
    (Rf_error)("Error while doing safe_sprintf");
  }
  
  /* advance write pointer and shrink remaining space */
  *poe    += n;
  *pavail -= (size_t)n;
}

