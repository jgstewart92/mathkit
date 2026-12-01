/* The C library used by some Clang builds omits the C11 complex constructor. */
#ifndef MK_MOM_LAYER_FFT_H
#define MK_MOM_LAYER_FFT_H

#include <complex.h>
#ifndef CMPLX
#include "mk_net.h"
#define CMPLX(re, im) mk_net_value_((double)(re), (double)(im))
#include "mk_fft.h"
#undef CMPLX
#else
#include "mk_fft.h"
#endif

#endif
