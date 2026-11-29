/* mathkit: the single-precision rules a GPU form is held to, on the CPU, so the CPU form of a single-precision pass gives
   the card's bits. Two rules:

   mk_ftz_begin, mk_ftz_end   flush-to-zero around a pass: denormal results become zero and denormal inputs read as zero,
                              as the cards' float32 does (some drivers flush and cannot be asked not to). x86-64 (and x86
                              with SSE): MXCSR's FTZ and DAZ bits; aarch64: FPCR's FZ bit (both directions, single and
                              double). Elsewhere mk_ftz_begin refuses (-1) and changes nothing, and MK_FTZ_HAVE is 0.
                              The mode is the calling thread's: each thread of a parallel pass sets its own. It flushes
                              double precision too. An expression the compiler folds at build time is not flushed: keep
                              the pass's data in memory. Nor is an operation the compiler reuses or moves: outside
                              #pragma STDC FENV_ACCESS ON clang assumes the default mode, so it may take a result made
                              from the same operands before mk_ftz_begin, or move an operation across mk_ftz_begin or
                              mk_ftz_end (at -O2 it dropped a flushed mk_recip_f32 of an x it had just inverted
                              unflushed, and used that result). Under clang, put the pragma at the start of the
                              function that runs the pass, or build that file with -ffp-model=strict. GCC has no such
                              pragma; it kept the operations between the two calls in this kit's tests at -O0 to -O3.
   mk_recip_f32               a reciprocal table for a shader that multiplies rather than divides in single precision:
                              each 1 / x made in double, then rounded to float. Under mk_ftz_begin a reciprocal under
                              FLT_MIN becomes zero, under clang too: it carries the pragma itself there (clang then
                              builds it one element at a time, not vectorized; GCC's build is unchanged).

   Header only, C23. */
#ifndef MK_F32_H
#define MK_F32_H
#include <stddef.h>
#if defined(__x86_64__) || defined(_M_X64) || (defined(__i386__) && defined(__SSE__))
#include <xmmintrin.h>
#define MK_FTZ_HAVE 1
#define MK_FTZ_X86_ 1
#elif defined(__aarch64__)
#define MK_FTZ_HAVE 1
#define MK_FTZ_ARM_ 1
#else
#define MK_FTZ_HAVE 0
#endif

/* flushing on: 0 with the mode before it in *saved, for mk_ftz_end; -1 (nothing changed) with no saved or on a machine
   whose mode this header cannot set */
static inline int mk_ftz_begin(unsigned long *saved)
{
    if (!saved) return -1;
#if defined(MK_FTZ_X86_)
    const unsigned csr = _mm_getcsr();
    *saved = csr;
#if defined(MK_MUTATE) && MK_MUTATE == 467
    _mm_setcsr(csr | 0x8000u); /* planted fault: FTZ without DAZ */
#else
    _mm_setcsr(csr | 0x8040u); /* FTZ (bit 15) and DAZ (bit 6) */
#endif
    return 0;
#elif defined(MK_FTZ_ARM_)
    unsigned long fpcr;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
    *saved = fpcr;
    fpcr |= 1ul << 24; /* FZ */
    __asm__ __volatile__("msr fpcr, %0" : : "r"(fpcr));
    return 0;
#else
    *saved = 0;
    return -1;
#endif
}
/* the mode mk_ftz_begin found, back (nothing where it refused) */
static inline void mk_ftz_end(unsigned long saved)
{
#if defined(MK_FTZ_X86_)
    _mm_setcsr((unsigned)saved);
#elif defined(MK_FTZ_ARM_)
    __asm__ __volatile__("msr fpcr, %0" : : "r"(saved));
#else
    (void)saved;
#endif
}

/* inv[i] = 1 / x[i], made in double and rounded to float */
static inline void mk_recip_f32(const double *x, float *inv, size_t n)
{
#if defined(__clang__) && MK_FTZ_HAVE
#pragma STDC FENV_ACCESS ON
#endif
    for (size_t i = 0; i < n; i++)
#if defined(MK_MUTATE) && MK_MUTATE == 468
        inv[i] = 1.0f / (float)x[i]; /* planted fault: made in single precision */
#else
        inv[i] = (float)(1.0 / x[i]);
#endif
}
#endif
