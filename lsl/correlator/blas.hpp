#pragma once

#include <algorithm>
#include <complex>
#include <cstdint>

#include "common.hpp"

/*
  Easy BLAS for C++
*/

// cblas_[sd]scal replacement
template<typename IType>
inline void blas_scal(const int N, 
                      const IType alpha, 
                      IType *X, 
                      const int incX) {
    for(int i=0; i<N; i++) {
        *X *= alpha;
        X += incX;
    }
    
    /* Was:
     *  cblas_sscal(N, alpha, X, incX);
     *  cblas_dscal(N, alpha, X, incX);
     */
}

// cbals_[cz]dotc_sub replacement
template<typename IType, typename OType>
inline void blas_dotc_sub(const int N, 
                          const IType* X, const int incX, 
                          const IType* Y, const int incY,
                          OType* dotc) {
    OType accum = 0.0;
    for(int i=0; i<N; i++) {
        accum += fcm(conj(*X), *Y);
        X += incX;
        Y += incY;
    }
    *dotc = accum;
    
    /* Was:
     *  cblas_cdotc_sub(N, X, incX, Y, incY, dotc);
     *  cblas_zdotc_sub(N, X, incX, Y, incY, dotc);
     */
}

// blas_dotc_sub but for 8+8-bit complex integers, aka CI8
template<typename OType>
inline void blas_dotc_sub(const int N,
                          const int8_t* X, const int incX,
                          const int8_t* Y, const int incY,
                          OType* dotc) {
    OType PX, PY, accum = 0.0;
    for(int i=0; i<N; i++) {
        PX = OType(*X, *(X+1));
        PY = OType(*Y, *(Y+1));
        accum += fcm(conj(PX), PY);
        X += 2*incX;
        Y += 2*incY;
    }
    *dotc = accum;
}


/*
  Optimized BLAS (OpenBLAS) helpers for the X engines
*/

#ifdef LSL_HAVE_OPENBLAS

#include <mutex>
#include <cblas.h>

// Working type for the BLAS calls - CI8 is unpacked to single precision
template<typename IType> struct blas_work_type          { typedef IType type; };
template<>               struct blas_work_type<int8_t>  { typedef Complex32 type; };

// C = A.B^H for row-major A (M x K) and B (N x K)
inline void blas_gemm_nc(const int M, const int N, const int K,
                         const Complex32* A, const int lda,
                         const Complex32* B, const int ldb,
                         Complex32* C, const int ldc) {
    const Complex32 one(1.0, 0.0), zero(0.0, 0.0);
    cblas_cgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, M, N, K,
                &one, A, lda, B, ldb, &zero, C, ldc);
}

inline void blas_gemm_nc(const int M, const int N, const int K,
                         const Complex64* A, const int lda,
                         const Complex64* B, const int ldb,
                         Complex64* C, const int ldc) {
    const Complex64 one(1.0, 0.0), zero(0.0, 0.0);
    cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, M, N, K,
                &one, A, lda, B, ldb, &zero, C, ldc);
}

// Upper triangle (row <= column) of C = A.A^H for row-major A (N x K)
inline void blas_herk_n(const int N, const int K,
                        const Complex32* A, const int lda,
                        Complex32* C, const int ldc) {
    cblas_cherk(CblasRowMajor, CblasUpper, CblasNoTrans, N, K,
                1.0f, A, lda, 0.0f, C, ldc);
}

inline void blas_herk_n(const int N, const int K,
                        const Complex64* A, const int lda,
                        Complex64* C, const int ldc) {
    cblas_zherk(CblasRowMajor, CblasUpper, CblasNoTrans, N, K,
                1.0, A, lda, 0.0, C, ldc);
}

// The nStand x nFFT matrix for channel c of a stand x channel x FFT array.
// Complex data is used in place (leading dimension nChan*nFFT); CI8 is
// unpacked into buffer (leading dimension nFFT).
template<typename IType>
inline const IType* blas_channel_rows(const IType* data, long nStand, long nChan, 
                                      long nFFT, long c, IType* buffer, int* ld) {
    *ld = (int) std::max(1L, nChan*nFFT);
    return data + c*nFFT;
}

inline const Complex32* blas_channel_rows(const int8_t* data, long nStand, long nChan,
                                          long nFFT, long c, Complex32* buffer, int* ld) {
    long s, f;
    const int8_t *row;
    for(s=0; s<nStand; s++) {
        row = data + 2*(s*nChan*nFFT + c*nFFT);
        for(f=0; f<nFFT; f++) {
            *(buffer + s*nFFT + f) = Complex32(*(row + 2*f), *(row + 2*f + 1));
        }
    }
    *ld = (int) std::max(1L, nFFT);
    return buffer;
}

// OpenBLAS is called from inside OpenMP loops so its own threading is turned
// off while any X engine in this module is running.  The first caller in saves
// the thread count and the last one out restores it.  This is per module so
// concurrent X engine calls into both _core and _stokes are not coordinated.
static inline void blas_threads_control(bool begin) {
    static std::mutex lock;
    static long users = 0;
    static int saved = 1;
    
    std::lock_guard<std::mutex> guard(lock);
    if( begin ) {
        if( users++ == 0 ) {
            saved = openblas_get_num_threads();
            openblas_set_num_threads(1);
        }
    } else {
        if( --users == 0 ) {
            openblas_set_num_threads(saved);
        }
    }
}

static inline void blas_threads_begin() {
    blas_threads_control(true);
}

static inline void blas_threads_end() {
    blas_threads_control(false);
}

#endif // LSL_HAVE_OPENBLAS
