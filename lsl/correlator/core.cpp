#include "Python.h"
#include <cmath>
#include <cstdint>
#include <complex>
#include <algorithm>
#include <fftw3.h>

#ifdef _OPENMP
    #include <omp.h>
    
    // OpenMP scheduling method
    #ifndef OMP_SCHEDULER
    #define OMP_SCHEDULER dynamic
    #endif
#endif

#include "numpy/arrayobject.h"
#include "numpy/npy_math.h"

#include "common.hpp"
#include "blas.hpp"

#ifndef LSL_CORE_TILE_SIZE
        #define LSL_CORE_TILE_SIZE 8
#endif



/*
Holder for window function callback
*/

static PyObject *windowFunc = NULL;


/*
Function to compute the interger and fractional delays for a set of inputs
*/

long compute_delay_components(long nStand, 
                              long nChan, 
                              double SampleRate, 
                              double const* delay,
                              long* fifo, 
                              double* frac) {
    long i, j;
    long fifoMax;
    double minDelay;
    
    // Find the minimum delay
#ifdef USE_TRUE_MINIMUM_DELAY
    minDelay = 1e9;
    for(i=0; i<nStand; i++) {
        for(j=0; j<nChan; j++) {
            if( *(delay + nChan*i + j) < minDelay ) {
                minDelay = *(delay + nChan*i + j);
            }
        }
    }
#else
    minDelay = 0.0;
#endif
    
    // Compute the FIFO and fractional delays
    fifoMax = 0.0;
    for(i=0; i<nStand; i++) {
        *(fifo + i) = lround( (*(delay + nChan*i + nChan/2) - minDelay) * SampleRate );
        if( *(fifo + i) > fifoMax) {
            fifoMax = *(fifo + i);
        }
        
        for(j=0; j<nChan; j++) {
            *(frac + nChan*i + j) = (*(delay + nChan*i + j) - minDelay) - (double) *(fifo + i)/SampleRate;
        }
    }
    
    return fifoMax;
}


/*
  Function to build the phase rotator
*/

template<typename OutType>
void compute_phase_rotator(long nStand, 
                           long nChan, 
                           double SampleRate, 
                           long ChanRef,
                           float norm,
                           double const* freq,
                           const long* fifo, 
                           const double* frac,
                           OutType* rot) {
    long ij, i, j;
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(i, j)
    #endif
    {
        #ifdef _OPENMP
            #pragma omp for schedule(OMP_SCHEDULER)
        #endif
        for(ij=0; ij<nStand*nChan; ij++) {
            i = ij / nChan;
            j = ij % nChan;
            *(rot + nChan*i + j)  = exp(TPI * *(freq + j) * *(frac + nChan*i + j));
            *(rot + nChan*i + j) *= exp(TPI * *(freq + ChanRef) / SampleRate * (double) *(fifo + i));
            *(rot + nChan*i + j) /= sqrt(norm);
        }
    }
}


/*
FFT Functions ("F-engines")
    1. FEngine - FFT a real or complex-valued collection of signals
*/


template<typename InType, typename OutType>
void compute_fengine_real(long nStand,
                          long nSamps,
                          long nFFT,
                          int nChan,
                          int nTap,
                          int Overlap,
                          int Clip,
                          double SampleRate,
                          InType const* data,
                          double const* freq,
                          long const* fifo,
                          double const* frac,
                          double const* window,
                          OutType* fdomain,
                          unsigned char* valid) {
    // Setup
    long t, i, j0, j1, j, k, l;
    long nTileFFT;
    
    // Create the FFTW plan     
    float *inP, *in;                          
    Complex32 *outP, *out;
    inP = (float*) fftwf_malloc(sizeof(float) * LSL_CORE_TILE_SIZE*2*nChan*nTap);
    outP = (Complex32*) fftwf_malloc(sizeof(Complex32) * LSL_CORE_TILE_SIZE*(nChan+1)*nTap);
    fftwf_plan p;
    int n[] = {2*nChan,};
    p = fftwf_plan_many_dft_r2c(1, n, LSL_CORE_TILE_SIZE*nTap, \
                                inP, NULL, 1, 2*nChan, \
                                reinterpret_cast<fftwf_complex*>(outP), NULL, 1, nChan+1, \
                                FFTW_ESTIMATE);
    
    Py_BEGIN_ALLOW_THREADS
    
    // Data indexing and access
    long secStart;
    nTileFFT = (nFFT + LSL_CORE_TILE_SIZE - 1) / LSL_CORE_TILE_SIZE;
    
    // Time-domain blanking control
    typename OutType::value_type cleanFactor[LSL_CORE_TILE_SIZE];
    
    // Pre-compute the phase rotation and scaling factor
    OutType* rot;
    rot = (OutType*) aligned64_malloc(sizeof(OutType) * nStand*nChan);
    compute_phase_rotator(nStand, nChan, SampleRate, 0, 2*nChan, freq, fifo, frac, rot);
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(in, out, i, j0, j1, j, k, l, secStart, cleanFactor)
    #endif
    {
        in = (float*) fftwf_malloc(sizeof(float) * LSL_CORE_TILE_SIZE*2*nChan*nTap);
        out = (Complex32*) fftwf_malloc(sizeof(Complex32) * LSL_CORE_TILE_SIZE*(nChan+1)*nTap);
        
        #ifdef _OPENMP
            #pragma omp for schedule(static)
        #endif
        for(t=0; t<nStand*nTileFFT; t++) {
            i = t / nTileFFT;
            j0 = (t % nTileFFT) * LSL_CORE_TILE_SIZE;
            j1 = std::min(j0 + LSL_CORE_TILE_SIZE, nFFT);
            
            secStart = *(fifo + i) + nSamps*i;
            
            for(j=j0; j<j1; j++) {
                cleanFactor[j-j0] = 1.0;
                
                for(k=0; k<2*nChan*nTap; k+=2) {
                    if( secStart + 2*nChan*j/Overlap - 2*nChan*(nTap-1) + k < nSamps*i ) {
                        in[2*nChan*nTap*(j-j0) + k] = 0.0;
                    } else {
                        in[2*nChan*nTap*(j-j0) + k] = (float) *(data + secStart + 2*nChan*j/Overlap - 2*nChan*(nTap-1) + k);
                    }
                    if( secStart + 2*nChan*j/Overlap - 2*nChan*(nTap-1) + k + 1 < nSamps*i ) {
                        in[2*nChan*nTap*(j-j0) + k+1] = 0.0;
                    } else {
                        in[2*nChan*nTap*(j-j0) + k+1] = (float) *(data + secStart + 2*nChan*j/Overlap - 2*nChan*(nTap-1) + k + 1);
                    }
                    
                    if( Clip && (fabs(in[2*nChan*nTap*(j-j0) + k]) >= Clip || fabs(in[2*nChan*nTap*(j-j0) + k+1]) >= Clip) ) {
                        cleanFactor[j-j0] = 0.0;
                    }
                    
                    if( window != NULL ) {
                        in[2*nChan*nTap*(j-j0) + k] *= *(window + k);
                        in[2*nChan*nTap*(j-j0) + k+1] *= *(window + k + 1);
                    }
                }
            }
            
            fftwf_execute_dft_r2c(p, \
                                  in, \
                                  reinterpret_cast<fftwf_complex*>(out));
            
            for(j=j0; j<j1; j++) {
                for(l=1; l<nTap; l++) {
                    for(k=0; k<nChan; k++) {
                        out[(nChan+1)*nTap*(j-j0) + k] += out[(nChan+1)*nTap*(j-j0) + k+l*(nChan+1)];
                    }
                }
            }
            
            for(k=0; k<nChan; k++) {
                for(j=j0; j<j1; j++) {
                    *(fdomain + nChan*nFFT*i + nFFT*k + j) = fcm(cleanFactor[j-j0] * out[(nChan+1)*nTap*(j-j0) + k],
                                                                 *(rot + nChan*i + k));
                }
            }
            
            for(j=j0; j<j1; j++) {
                *(valid + nFFT*i + j) = (unsigned char) cleanFactor[j-j0];
            }
        }
        
        fftwf_free(in);
        fftwf_free(out);
    }
    aligned64_free(rot);
    
    Py_END_ALLOW_THREADS
    
    fftwf_destroy_plan(p);
    fftwf_free(inP);
    fftwf_free(outP);
}


template<typename InType, typename OutType>
void compute_fengine_complex(long nStand,
                             long nSamps,
                             long nFFT,
                             int nChan,
                             int nTap,
                             int Overlap,
                             int Clip,
                             double SampleRate,
                             InType const* data,
                             double const* freq,
                             long const* fifo,
                             double const* frac,
                             double const* window,
                             OutType* fdomain,
                             unsigned char* valid) {
    // Setup
    long t, i, j0, j1, j, k, l;
    long nTileFFT;
    
    // Create the FFTW plan
    Complex32 *inP, *in;
    inP = (Complex32*) fftwf_malloc(sizeof(Complex32) * LSL_CORE_TILE_SIZE*nChan*nTap);
    fftwf_plan p;
    int n[] = {nChan,};
    p = fftwf_plan_many_dft(1, n, LSL_CORE_TILE_SIZE*nTap, \
                          reinterpret_cast<fftwf_complex*>(inP), NULL, 1, nChan, \
                          reinterpret_cast<fftwf_complex*>(inP), NULL, 1, nChan, \
                          FFTW_FORWARD, FFTW_ESTIMATE);
    
    Py_BEGIN_ALLOW_THREADS
    
    // Data indexing and access
    long secStart;
    nTileFFT = (nFFT + LSL_CORE_TILE_SIZE - 1) / LSL_CORE_TILE_SIZE;
    
    // Time-domain blanking control
    typename OutType::value_type cleanFactor[LSL_CORE_TILE_SIZE];
    
    // Pre-compute the phase rotation and scaling factor
    OutType* rot;
    rot = (OutType*) aligned64_malloc(sizeof(OutType) * nStand*nChan);
    compute_phase_rotator(nStand, nChan, SampleRate, nChan/2, nChan, freq, fifo, frac, rot);
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(in, i, j0, j1, j, k, l, secStart, cleanFactor)
    #endif
    {
        in = (Complex32*) fftwf_malloc(sizeof(Complex32) * LSL_CORE_TILE_SIZE*nChan*nTap);
        
        #ifdef _OPENMP
            #pragma omp for schedule(static)
        #endif
        for(t=0; t<nStand*nTileFFT; t++) {
            i = t / nTileFFT;
            j0 = (t % nTileFFT) * LSL_CORE_TILE_SIZE;
            j1 = std::min(j0 + LSL_CORE_TILE_SIZE, nFFT);
            
            for(j=j0; j<j1; j++) {
                cleanFactor[j-j0] = 1.0;
                secStart = *(fifo + i) + nSamps*i + nChan*j/Overlap;
                
                for(k=0; k<nChan*nTap; k++) {
                    if( secStart - nChan*(nTap-1) + k < nSamps*i ) {
                        in[nChan*nTap*(j-j0) + k] = 0.0;
                    } else {
                        in[nChan*nTap*(j-j0) + k] = Complex32(*(data + 2*secStart - 2*nChan*(nTap-1) + 2*k + 0), \
                                                              *(data + 2*secStart - 2*nChan*(nTap-1) + 2*k + 1));
                    }
                    
                    if( Clip && abs(in[nChan*nTap*(j-j0) + k]) >= Clip ) {
                        cleanFactor[j-j0] = 0.0;
                    }
                    
                    if( window != NULL ) {
                        in[nChan*nTap*(j-j0) + k] *= *(window + k);
                    }
                }
            }
            
            fftwf_execute_dft(p, \
                              reinterpret_cast<fftwf_complex*>(in), \
                              reinterpret_cast<fftwf_complex*>(in));
            
            for(j=j0; j<j1; j++) {
                for(l=1; l<nTap; l++) {
                    for(k=0; k<nChan; k++) {
                        in[nChan*nTap*(j-j0) + k] += in[nChan*nTap*(j-j0) + k+l*nChan];
                    }
                }
            }
            
            for(k=0; k<nChan/2; k++) {
                for(j=j0; j<j1; j++) {
                    *(fdomain + nChan*nFFT*i + nFFT*k + j) = fcm(cleanFactor[j-j0] * in[nChan*nTap*(j-j0) + k+nChan/2+nChan%2],
                                                                 *(rot + nChan*i + k));
                }
            }
            for(k=nChan/2; k<nChan; k++) {
                for(j=j0; j<j1; j++) {
                    *(fdomain + nChan*nFFT*i + nFFT*k + j) = fcm(cleanFactor[j-j0] * in[nChan*nTap*(j-j0) + k-nChan/2],
                                                                 *(rot + nChan*i + k));
                }
            }
            
            for(j=j0; j<j1; j++) {
                *(valid + nFFT*i + j) = (unsigned char) cleanFactor[j-j0];
            }
        }
        
        fftwf_free(in);
    }
    aligned64_free(rot);
    
    Py_END_ALLOW_THREADS
    
    fftwf_destroy_plan(p);
    fftwf_free(inP);
}


static PyObject *FEngine(PyObject *self, PyObject *args, PyObject *kwds) {
    PyObject *signals, *freqs, *delays, *window=Py_None, *signalsF;
    PyArrayObject *data=NULL, *freq=NULL, *delay=NULL, *dataF=NULL, *validF=NULL, *windowData=NULL;
    int isReal;
    int nChan = 64;
    int Overlap = 1;
    int Clip = 0;
    double SampleRate = 196.0e6;

    long nStand, nSamps, nFFT;
    
    char const* kwlist[] = {"signals", "freqs", "delays", "LFFT", "overlap", "sample_rate", "clip_level", "window", NULL};
    if(!PyArg_ParseTupleAndKeywords(args, kwds, "OOO|iidiO:set_callback", const_cast<char **>(kwlist), &signals, &freqs, &delays, &nChan, &Overlap, &SampleRate, &Clip, &window)) {
        PyErr_Format(PyExc_RuntimeError, "Invalid parameters");
        goto fail;
    } else {
        if(!PyCallable_Check(window) && window != Py_None) {
            PyErr_Format(PyExc_TypeError, "window must be a callable function or None");
            goto fail;
        }
        Py_XINCREF(window);
        Py_XDECREF(windowFunc);
        windowFunc = window;
    }

    // Bring the data into C and make it usable
    data = (PyArrayObject *) PyArray_ContiguousFromObject(signals, 
                                                        PyArray_TYPE((PyArrayObject *) signals), 
                                                        2, 3);
    freq = (PyArrayObject *) PyArray_ContiguousFromObject(freqs, NPY_DOUBLE, 1, 1);
    delay = (PyArrayObject *) PyArray_ContiguousFromObject(delays, NPY_DOUBLE, 2, 2);
    if( data == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals array as a 2-D array");
        goto fail;
    }
    if( freq == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input freq array to 1-D double");
        goto fail;
    }
    if( delay == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input delay array to 2-D double");
        goto fail;
    }
    
    // Check data dimensions
    if(PyArray_DIM(data, 0) != PyArray_DIM(delay, 0)) {
        PyErr_Format(PyExc_RuntimeError, "signals and delays have different stand counts");
        goto fail;
    }
    
    if(nChan != PyArray_DIM(freq, 0)) {
        PyErr_Format(PyExc_RuntimeError, "freqs has a different channel count than nChan");
        goto fail;
    }
    
    if(PyArray_DIM(freq, 0) != PyArray_DIM(delay, 1)) {
        PyErr_Format(PyExc_RuntimeError, "freqs and delays have different channel counts");
        goto fail;
    }
    
    // Get the properties of the data
    nStand = (long) PyArray_DIM(data, 0);
    nSamps = (long) PyArray_DIM(data, 1);
    isReal = 1 - PyArray_LSL_ISCOMPLEX(data, 2);
    if( PyArray_NDIM(data) == 3 && PyArray_TYPE(data) != NPY_INT8 ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals array as a 2-D array");
        goto fail;
    }
    
    // Calculate the windowing function
    if( windowFunc != Py_None ) {
        window = Py_BuildValue("(i)", (1+isReal)*nChan);
        window = PyObject_CallObject(windowFunc, window);
        windowData = (PyArrayObject *) PyArray_ContiguousFromObject(window, NPY_DOUBLE, 1, 1);
        Py_DECREF(window);
    }
    
    // Compute the integer sample offset and the fractional sample delay for each stand
    long *fifo, fifoMax;
    double *frac;
    fifo = (long *) aligned64_malloc(nStand*sizeof(long));
    frac = (double *) aligned64_malloc(nStand*nChan*sizeof(double));
    if( fifo == NULL || frac == NULL ) {
        PyErr_Format(PyExc_MemoryError, "Cannot create fifo/fractional delay arrays");
        goto fail;
    }
    fifoMax = compute_delay_components(nStand, nChan, SampleRate, \
                                       (double*) PyArray_DATA(delay), fifo, frac);
    
    // Find out how large the output array needs to be and initialize it
    nFFT = (nSamps - fifoMax) / (((1+isReal)*nChan)/Overlap) - ((1+isReal)*nChan)/(((1+isReal)*nChan)/Overlap) + 1;
    npy_intp dims[3];
    dims[0] = (npy_intp) nStand;
    dims[1] = (npy_intp) nChan;
    dims[2] = (npy_intp) nFFT;
    dataF = (PyArrayObject*) PyArray_ZEROS(3, dims, NPY_COMPLEX64, 0);
    if(dataF == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create output array");
        aligned64_free(fifo);
        aligned64_free(frac);
        goto fail;
    }
    
    // Create an array to store whether or not the FFT window is valid (1) or not (0)
    npy_intp dimsV[2];
    dimsV[0] = (npy_intp) nStand;
    dimsV[1] = (npy_intp) nFFT;
    validF = (PyArrayObject*) PyArray_ZEROS(2, dimsV, NPY_UINT8, 0);
    if(validF == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create valid index array");
        aligned64_free(fifo);
        aligned64_free(frac);
        goto fail;
    }
    
#define LAUNCH_FENGINE_REAL(IterType) \
        compute_fengine_real<IterType>(nStand, nSamps, nFFT, nChan, 1, Overlap, Clip, SampleRate, \
                                       (IterType*) PyArray_DATA(data), \
                                       (double*) PyArray_DATA(freq), \
                                       (long*) fifo, (double*) frac, \
                                       (double*) PyArray_SAFE_DATA(windowData), \
                                       (Complex32*) PyArray_DATA(dataF), \
                                       (unsigned char*) PyArray_DATA(validF))
#define LAUNCH_FENGINE_COMPLEX(IterType) \
        compute_fengine_complex<IterType>(nStand, nSamps, nFFT, nChan, 1, Overlap, Clip, SampleRate, \
                                          (IterType*) PyArray_DATA(data), \
                                          (double*) PyArray_DATA(freq), \
                                          (long*) fifo, (double*) frac, \
                                          (double*) PyArray_SAFE_DATA(windowData), \
                                          (Complex32*) PyArray_DATA(dataF), \
                                          (unsigned char*) PyArray_DATA(validF))
    
    switch( PyArray_LSL_TYPE(data, 2) ){
        case( NPY_INT8       ): LAUNCH_FENGINE_REAL(int8_t);    break;
        case( NPY_INT16      ): LAUNCH_FENGINE_REAL(int16_t);   break;
        case( NPY_INT32      ): LAUNCH_FENGINE_REAL(int);       break;
        case( NPY_INT64      ): LAUNCH_FENGINE_REAL(long);      break;
        case( NPY_FLOAT32    ): LAUNCH_FENGINE_REAL(float);     break;
        case( NPY_FLOAT64    ): LAUNCH_FENGINE_REAL(double);    break;
        case( LSL_CI8        ): LAUNCH_FENGINE_COMPLEX(int8_t); break;
        case( NPY_COMPLEX64  ): LAUNCH_FENGINE_COMPLEX(float);  break;
        case( NPY_COMPLEX128 ): LAUNCH_FENGINE_COMPLEX(double); break;
        default: PyErr_Format(PyExc_RuntimeError, "Unsupport input data type"); goto fail;
    }
        
#undef LAUNCH_FENGINE_REAL
#undef LAUNCH_FENGINE_COMPLEX
    
    aligned64_free(frac);
    aligned64_free(fifo);
    
    signalsF = Py_BuildValue("(OO)", PyArray_Return(dataF), PyArray_Return(validF));
    
    Py_XDECREF(data);
    Py_XDECREF(freq);
    Py_XDECREF(delay);
    Py_XDECREF(windowData);
    Py_XDECREF(dataF);
    Py_XDECREF(validF);
    
    return signalsF;
    
fail:
    Py_XDECREF(data);
    Py_XDECREF(freq);
    Py_XDECREF(delay);
    Py_XDECREF(windowData);
    Py_XDECREF(dataF);
    Py_XDECREF(validF);
    
    return NULL;
}

PyDoc_STRVAR(FEngine_doc, \
"Perform a series of overlapped Fourier transforms on real-valued data using\n\
OpenMP and windows.\n\
\n\
Input arguments are:\n\
 * signals: 2-D numpy (stands by samples) array of data to FFT\n\
 * frequency: 1-D numpy.double array of frequency values in Hz for the\n\
              FFT channels\n\
 * delays: 1-D numpy.double array of delays to apply to each stand\n\
\n\
Input keywords are:\n\
 * LFFT: number of FFT channels to make (default=64)\n\
 * overlap: number of overlapped FFTs to use (default=1)\n\
 * sample_rate: sample rate of the data (default=196e6)\n\
 * window: Callable Python function for generating the window or None for no\n\
           window\n\
 * clip_level: count value of 'bad' data.  FFT windows with instantaneous\n\
               powers greater than or equal to this value greater are zeroed.  \n\
               Setting the ClipLeve to zero disables time-domain blanking\n\
\n\
Outputs:\n\
 * fsignals: 3-D numpy.complex64 (stands by channels by FFT_set) of FFTd\n\
             data\n\
 * valid: 2-D numpy.uint8 (stands by FFT_set) of whether or not the FFT\n\
          set is valid (1) or not (0)\n\
");


static PyObject *PFBEngine(PyObject *self, PyObject *args, PyObject *kwds) {
    PyObject *signals, *freqs, *delays, *window=Py_None, *signalsF;
    PyArrayObject *data=NULL, *freq=NULL, *delay=NULL, *dataF=NULL, *validF=NULL;
    int isReal;
    int nChan = 64;
    int nTap = PFB_NTAP;
    int Overlap = 1;
    int Clip = 0;
    double SampleRate = 196.0e6;

    long nStand, nSamps, nFFT;
    double *pfb = NULL;
    
    char const* kwlist[] = {"signals", "freqs", "delays", "LFFT", "overlap", "sample_rate", "clip_level", "window", NULL};
    if(!PyArg_ParseTupleAndKeywords(args, kwds, "OOO|iidiO:set_callback", const_cast<char **>(kwlist), &signals, &freqs, &delays, &nChan, &Overlap, &SampleRate, &Clip, &window)) {
        PyErr_Format(PyExc_RuntimeError, "Invalid parameters");
        goto fail;
    } else {
        if(!PyCallable_Check(window) && window != Py_None) {
            PyErr_Format(PyExc_TypeError, "window must be a callable function or None");
            goto fail;
        }
        Py_XINCREF(window);
        Py_XDECREF(windowFunc);
        windowFunc = window;
    }

    // Bring the data into C and make it usable
    data = (PyArrayObject *) PyArray_ContiguousFromObject(signals, 
                                                        PyArray_TYPE((PyArrayObject *) signals), 
                                                        2, 3);
    freq = (PyArrayObject *) PyArray_ContiguousFromObject(freqs, NPY_DOUBLE, 1, 1);
    delay = (PyArrayObject *) PyArray_ContiguousFromObject(delays, NPY_DOUBLE, 2, 2);
    if( data == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals array as a 2-D array");
        goto fail;
    }
    if( freq == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input freq array to 1-D double");
        goto fail;
    }
    if( delay == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input delay array to 2-D double");
        goto fail;
    }
    
    // Check data dimensions
    if(PyArray_DIM(data, 0) != PyArray_DIM(delay, 0)) {
        PyErr_Format(PyExc_RuntimeError, "signals and delays have different stand counts");
        goto fail;
    }
    
    if(nChan != PyArray_DIM(freq, 0)) {
        PyErr_Format(PyExc_RuntimeError, "freqs has a different channel count than nChan");
        goto fail;
    }
    
    if(PyArray_DIM(freq, 0) != PyArray_DIM(delay, 1)) {
        PyErr_Format(PyExc_RuntimeError, "freqs and delays have different channel counts");
        goto fail;
    }
    
    // Get the properties of the data
    nStand = (long) PyArray_DIM(data, 0);
    nSamps = (long) PyArray_DIM(data, 1);
    isReal = 1 - PyArray_LSL_ISCOMPLEX(data, 2);
    if( PyArray_NDIM(data) == 3 && PyArray_TYPE(data) != NPY_INT8 ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals array as a 2-D array");
        goto fail;
    }
    
    // Calculate the windowing function for the PFB
    pfb = (double*) aligned64_malloc(sizeof(double) * (1+isReal)*nChan*nTap);
    for(int i=0; i<(1+isReal)*nChan*nTap; i++) {
        *(pfb + i) = sinc((i - (1+isReal)*nChan*nTap/2.0 + 0.5)/((1+isReal)*nChan));
        *(pfb + i) *= hamming(2*NPY_PI*i/((1+isReal)*nChan*nTap));
    }
    
    // Compute the integer sample offset and the fractional sample delay for each stand
    long *fifo, fifoMax;
    double *frac;
    fifo = (long *) aligned64_malloc(nStand*sizeof(long));
    frac = (double *) aligned64_malloc(nStand*nChan*sizeof(double));
    if( fifo == NULL || frac == NULL ) {
        PyErr_Format(PyExc_MemoryError, "Cannot create fifo/fractional delay arrays");
        goto fail;
    }
    fifoMax = compute_delay_components(nStand, nChan, SampleRate, \
                                       (double*) PyArray_DATA(delay), fifo, frac);
    
    // Find out how large the output array needs to be and initialize it
    nFFT = (nSamps - fifoMax) / (((1+isReal)*nChan)/Overlap) - ((1+isReal)*nChan)/(((1+isReal)*nChan)/Overlap) + 1;
    npy_intp dims[3];
    dims[0] = (npy_intp) nStand;
    dims[1] = (npy_intp) nChan;
    dims[2] = (npy_intp) nFFT;
    dataF = (PyArrayObject*) PyArray_ZEROS(3, dims, NPY_COMPLEX64, 0);
    if(dataF == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create output array");
        aligned64_free(fifo);
        aligned64_free(frac);
        goto fail;
    }
    
    // Create an array to store whether or not the FFT window is valid (1) or not (0)
    npy_intp dimsV[2];
    dimsV[0] = (npy_intp) nStand;
    dimsV[1] = (npy_intp) nFFT;
    validF = (PyArrayObject*) PyArray_ZEROS(2, dimsV, NPY_UINT8, 0);
    if(validF == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create valid index array");
        aligned64_free(fifo);
        aligned64_free(frac);
        goto fail;
    }
    
#define LAUNCH_PFBENGINE_REAL(IterType) \
        compute_fengine_real<IterType>(nStand, nSamps, nFFT, nChan, nTap, Overlap, Clip, SampleRate, \
                                       (IterType*) PyArray_DATA(data), \
                                       (double*) PyArray_DATA(freq), \
                                       (long*) fifo, (double*) frac, \
                                       pfb, \
                                       (Complex32*) PyArray_DATA(dataF), \
                                       (unsigned char*) PyArray_DATA(validF))
#define LAUNCH_PFBENGINE_COMPLEX(IterType) \
        compute_fengine_complex<IterType>(nStand, nSamps, nFFT, nChan, nTap, Overlap, Clip, SampleRate, \
                                          (IterType*) PyArray_DATA(data), \
                                          (double*) PyArray_DATA(freq), \
                                          (long*) fifo, (double*) frac, \
                                          pfb, \
                                          (Complex32*) PyArray_DATA(dataF), \
                                          (unsigned char*) PyArray_DATA(validF))
    
    switch( PyArray_LSL_TYPE(data, 2) ){
        case( NPY_INT8       ): LAUNCH_PFBENGINE_REAL(int8_t);    break;
        case( NPY_INT16      ): LAUNCH_PFBENGINE_REAL(int16_t);   break;
        case( NPY_INT32      ): LAUNCH_PFBENGINE_REAL(int);       break;
        case( NPY_INT64      ): LAUNCH_PFBENGINE_REAL(long);      break;
        case( NPY_FLOAT32    ): LAUNCH_PFBENGINE_REAL(float);     break;
        case( NPY_FLOAT64    ): LAUNCH_PFBENGINE_REAL(double);    break;
        case( LSL_CI8        ): LAUNCH_PFBENGINE_COMPLEX(int8_t); break;
        case( NPY_COMPLEX64  ): LAUNCH_PFBENGINE_COMPLEX(float);  break;
        case( NPY_COMPLEX128 ): LAUNCH_PFBENGINE_COMPLEX(double); break;
        default: PyErr_Format(PyExc_RuntimeError, "Unsupport input data type"); goto fail;
    }
        
#undef LAUNCH_PFBENGINE_REAL
#undef LAUNCH_PFBENGINE_COMPLEX
    
    aligned64_free(frac);
    aligned64_free(fifo);
    aligned64_free(pfb);
    
    signalsF = Py_BuildValue("(OO)", PyArray_Return(dataF), PyArray_Return(validF));
    
    Py_XDECREF(data);
    Py_XDECREF(freq);
    Py_XDECREF(delay);
    Py_XDECREF(dataF);
    Py_XDECREF(validF);
    
    return signalsF;
    
fail:
    if( pfb != NULL ) {
        aligned64_free(pfb);
    }
    Py_XDECREF(data);
    Py_XDECREF(freq);
    Py_XDECREF(delay);
    Py_XDECREF(dataF);
    Py_XDECREF(validF);
    
    return NULL;
}

PyDoc_STRVAR(PFBEngine_doc, \
"Perform a series of overlapped polyphase filter bank transforms (4-tap plus a\n\
Hanning window) on real-valued data using\n\
OpenMP and windows.\n\
\n\
Input arguments are:\n\
 * signals: 2-D numpy (stands by samples) array of data to FFT\n\
 * frequency: 1-D numpy.double array of frequency values in Hz for the\n\
              FFT channels\n\
 * delays: 1-D numpy.double array of delays to apply to each stand\n\
\n\
Input keywords are:\n\
 * LFFT: number of FFT channels to make (default=64)\n\
 * overlap: number of overlapped FFTs to use (default=1)\n\
 * sample_rate: sample rate of the data (default=196e6)\n\
 * window: Callable Python function for generating the window or None for no\n\
           window\n\
 * clip_level: count value of 'bad' data.  FFT windows with instantaneous\n\
               powers greater than or equal to this value greater are zeroed.  \n\
               Setting the ClipLeve to zero disables time-domain blanking\n\
\n\
Outputs:\n\
 * fsignals: 3-D numpy.complex64 (stands by channels by FFT_set) of FFTd\n\
             data\n\
 * valid: 2-D numpy.uint8 (stands by FFT_set) of whether or not the FFT\n\
          set is valid (1) or not (0)\n\
");


/*
Cross-Multiplication And Accumulation Function ("X Engines")
    1. XEngine2 - XMAC two collections of signals
*/

#ifdef LSL_HAVE_OPENBLAS

/*
  BLAS-backed X engines.  For each channel c the data for all stands form an
  nStand x nFFT matrix D_c so that the visibilities for that channel are the
  matrix product D1_c . D2_c^H, i.e., element [s1][s2] is
    sum_f data1[s1][c][f] * conj(data2[s2][c][f]).
  Baseline bl = (s1, s2) with s1 <= s2 is then pulled from row s1, column s2.
*/

template<typename InType, typename OutType>
void compute_xengine_two(long nStand,
                         long nChan,
                         long nFFT,
                         long nBL,
                         InType const* data1,
                         InType const* data2,
                         unsigned char const* valid1,
                         unsigned char const* valid2,
                         OutType* dataA) {
    // Setup
    Py_BEGIN_ALLOW_THREADS
    
    typedef typename blas_work_type<InType>::type WorkType;
    typedef typename WorkType::value_type WorkReal;
    constexpr bool unpack = std::is_same<InType, int8_t>::value;
    
    // If both inputs are the same only the upper triangle is needed
    bool same = (data1 == data2);
    
    // Mapper for baseline number to stand 1, stand 2
    long s1, s2, *mapper;
    long k = 0;
    mapper = (long*) aligned64_malloc(nBL*2 * sizeof(long));
    for(s1=0; s1<nStand; s1++) {
        for(s2=s1; s2<nStand; s2++) {
            mapper[2*k] = s1;
            mapper[2*k+1] = s2;
            k++;
        }
    }
    
    // Time-domain blanking control
    long bl, c, f;
    long *nActVis;
    nActVis = (long*) aligned64_malloc(nBL * sizeof(long));
    
    #ifdef _OPENMP
        #pragma omp parallel for schedule(static) private(f)
    #endif
    for(bl=0; bl<nBL; bl++) {
        *(nActVis + bl) = 0;
        for(f=0; f<nFFT; f++) {
            *(nActVis + bl) += (long) (*(valid1 + mapper[2*bl]*nFFT + f) & *(valid2 + mapper[2*bl+1]*nFFT + f));
        }
    }
    
    // Cross-multiplication and accumulation
    int nBlasThreads = blas_threads_begin();
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(bl, c)
    #endif
    {
        int ld1, ld2;
        WorkType const *rows1, *rows2;
        WorkType *gram, *buffer1 = NULL, *buffer2 = NULL;
        gram = (WorkType*) aligned64_malloc(nStand*nStand * sizeof(WorkType));
        if( unpack ) {
            buffer1 = (WorkType*) aligned64_malloc(nStand*nFFT * sizeof(WorkType));
            if( !same ) {
                buffer2 = (WorkType*) aligned64_malloc(nStand*nFFT * sizeof(WorkType));
            }
        }
        
        #ifdef _OPENMP
            #pragma omp for schedule(OMP_SCHEDULER)
        #endif
        for(c=0; c<nChan; c++) {
            rows1 = blas_channel_rows(data1, nStand, nChan, nFFT, c, buffer1, &ld1);
            if( same ) {
                blas_herk_n(nStand, nFFT, rows1, ld1, gram, nStand);
            } else {
                rows2 = blas_channel_rows(data2, nStand, nChan, nFFT, c, buffer2, &ld2);
                blas_gemm_nc(nStand, nStand, nFFT, rows1, ld1, rows2, ld2, gram, nStand);
            }
            
            for(bl=0; bl<nBL; bl++) {
                *(dataA + bl*nChan + c) = OutType(*(gram + mapper[2*bl]*nStand + mapper[2*bl+1]) / (WorkReal) *(nActVis + bl));
            }
        }
        
        aligned64_free(gram);
        aligned64_free(buffer1);
        aligned64_free(buffer2);
    }
    
    blas_threads_end(nBlasThreads);
    
    aligned64_free(nActVis);
    aligned64_free(mapper);
    
    Py_END_ALLOW_THREADS
    
}


template<typename InType, typename OutType>
void compute_xengine_three(long nStand,
                           long nChan,
                           long nFFT,
                           long nBL,
                           InType const* dataX,
                           InType const* dataY,
                           unsigned char const* validX,
                           unsigned char const* validY,
                           OutType* dataA) {
    // Setup
    Py_BEGIN_ALLOW_THREADS
    
    typedef typename blas_work_type<InType>::type WorkType;
    typedef typename WorkType::value_type WorkReal;
    constexpr bool unpack = std::is_same<InType, int8_t>::value;
    
    // Mapper for baseline number to stand 1, stand 2
    long s1, s2, *mapper;
    long k = 0;
    mapper = (long*) aligned64_malloc(nBL*2 * sizeof(long));
    for(s1=0; s1<nStand; s1++) {
        for(s2=s1; s2<nStand; s2++) {
            mapper[2*k] = s1;
            mapper[2*k+1] = s2;
            k++;
        }
    }
    
    // Time-domain blanking control - XX, XY, YX, and YY
    long bl, c, f;
    long *nActVis;
    nActVis = (long*) aligned64_malloc(4*nBL * sizeof(long));
    
    #ifdef _OPENMP
        #pragma omp parallel for schedule(static) private(f)
    #endif
    for(bl=0; bl<nBL; bl++) {
        *(nActVis + 4*bl + 0) = 0;
        *(nActVis + 4*bl + 1) = 0;
        *(nActVis + 4*bl + 2) = 0;
        *(nActVis + 4*bl + 3) = 0;
        for(f=0; f<nFFT; f++) {
            *(nActVis + 4*bl + 0) += (long) (*(validX + mapper[2*bl]*nFFT + f) & *(validX + mapper[2*bl+1]*nFFT + f));
            *(nActVis + 4*bl + 1) += (long) (*(validX + mapper[2*bl]*nFFT + f) & *(validY + mapper[2*bl+1]*nFFT + f));
            *(nActVis + 4*bl + 2) += (long) (*(validY + mapper[2*bl]*nFFT + f) & *(validX + mapper[2*bl+1]*nFFT + f));
            *(nActVis + 4*bl + 3) += (long) (*(validY + mapper[2*bl]*nFFT + f) & *(validY + mapper[2*bl+1]*nFFT + f));
        }
    }
    
    // Cross-multiplication and accumulation
    int nBlasThreads = blas_threads_begin();
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(bl, c, s1, s2)
    #endif
    {
        int ldX, ldY;
        WorkType const *rowsX, *rowsY;
        WorkType *gramXX, *gramXY, *gramYY, *bufferX = NULL, *bufferY = NULL;
        gramXX = (WorkType*) aligned64_malloc(3*nStand*nStand * sizeof(WorkType));
        gramXY = gramXX + nStand*nStand;
        gramYY = gramXX + 2*nStand*nStand;
        if( unpack ) {
            bufferX = (WorkType*) aligned64_malloc(nStand*nFFT * sizeof(WorkType));
            bufferY = (WorkType*) aligned64_malloc(nStand*nFFT * sizeof(WorkType));
        }
        
        #ifdef _OPENMP
            #pragma omp for schedule(OMP_SCHEDULER)
        #endif
        for(c=0; c<nChan; c++) {
            rowsX = blas_channel_rows(dataX, nStand, nChan, nFFT, c, bufferX, &ldX);
            rowsY = blas_channel_rows(dataY, nStand, nChan, nFFT, c, bufferY, &ldY);
            blas_herk_n(nStand, nFFT, rowsX, ldX, gramXX, nStand);
            blas_gemm_nc(nStand, nStand, nFFT, rowsX, ldX, rowsY, ldY, gramXY, nStand);
            blas_herk_n(nStand, nFFT, rowsY, ldY, gramYY, nStand);
            
            for(bl=0; bl<nBL; bl++) {
                s1 = mapper[2*bl];
                s2 = mapper[2*bl+1];
                
                // XX
                *(dataA + 0*nBL*nChan + bl*nChan + c) = OutType(*(gramXX + s1*nStand + s2) / (WorkReal) *(nActVis + 4*bl + 0));
                
                // XY
                *(dataA + 1*nBL*nChan + bl*nChan + c) = OutType(*(gramXY + s1*nStand + s2) / (WorkReal) *(nActVis + 4*bl + 1));
                
                // YX - the Hermitian transpose of XY
                *(dataA + 2*nBL*nChan + bl*nChan + c) = OutType(conj(*(gramXY + s2*nStand + s1)) / (WorkReal) *(nActVis + 4*bl + 2));
                
                // YY
                *(dataA + 3*nBL*nChan + bl*nChan + c) = OutType(*(gramYY + s1*nStand + s2) / (WorkReal) *(nActVis + 4*bl + 3));
            }
        }
        
        aligned64_free(gramXX);
        aligned64_free(bufferX);
        aligned64_free(bufferY);
    }
    
    blas_threads_end(nBlasThreads);
    
    aligned64_free(nActVis);
    aligned64_free(mapper);
    
    Py_END_ALLOW_THREADS
    
}

#else // LSL_HAVE_OPENBLAS

template<typename InType, typename OutType>
void compute_xengine_two(long nStand,
                         long nChan,
                         long nFFT,
                         long nBL,
                         InType const* data1,
                         InType const* data2,
                         unsigned char const* valid1,
                         unsigned char const* valid2,
                         OutType* dataA) {
    // Setup
    Py_BEGIN_ALLOW_THREADS
    
    constexpr int scale = std::is_same<InType, int8_t>::value ? 2 : 1;
    
    // Mapper for baseline number to stand 1, stand 2
    long s1, s2, *mapper;
    long k = 0;
    mapper = (long*) aligned64_malloc(nBL*2 * sizeof(long));
    for(s1=0; s1<nStand; s1++) {
        for(s2=s1; s2<nStand; s2++) {
            mapper[2*k] = s1;
            mapper[2*k+1] = s2;
            k++;
        }
    }
    
    // Cross-multiplication and accumulation
    long bl, c, f;
    OutType tempVis;
    
    // Time-domain blanking control
    long nActVis;
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(c, f, nActVis, tempVis)
    #endif
    {
        #ifdef _OPENMP
            #pragma omp for schedule(OMP_SCHEDULER)
        #endif
        for(bl=0; bl<nBL; bl++) {
            nActVis = 0;
            for(f=0; f<nFFT; f++) {
                nActVis += (long) (*(valid1 + mapper[2*bl]*nFFT + f) & *(valid2 + mapper[2*bl+1]*nFFT + f));
            }
            
            for(c=0; c<nChan; c++) {
                blas_dotc_sub(nFFT, (data2 + scale*mapper[2*bl+1]*nChan*nFFT + scale*c*nFFT), 1, (data1 + scale*mapper[2*bl]*nChan*nFFT + scale*c*nFFT), 1, &tempVis);
                *(dataA + bl*nChan + c) = tempVis / (float) nActVis;
            }
        }
    }
    
    aligned64_free(mapper);
    
    Py_END_ALLOW_THREADS
    
}


template<typename InType, typename OutType>
void compute_xengine_three(long nStand,
                           long nChan,
                           long nFFT,
                           long nBL,
                           InType const* dataX,
                           InType const* dataY,
                           unsigned char const* validX,
                           unsigned char const* validY,
                           OutType* dataA) {
    // Setup
    Py_BEGIN_ALLOW_THREADS
    
    constexpr int scale = std::is_same<InType, int8_t>::value ? 2 : 1;
    
    // Mapper for baseline number to stand 1, stand 2
    long s1, s2, *mapper;
    long k = 0;
    mapper = (long*) aligned64_malloc(nBL*2 * sizeof(long));
    for(s1=0; s1<nStand; s1++) {
        for(s2=s1; s2<nStand; s2++) {
            mapper[2*k] = s1;
            mapper[2*k+1] = s2;
            k++;
        }
    }
    
    // Cross-multiplication and accumulation
    long bl, c, f;
    OutType tempVis;
    
    // Time-domain blanking control
    long nActVisPureX, nActVisPureY, nActVisCross0, nActVisCross1;
    
    #ifdef _OPENMP
        #pragma omp parallel default(shared) private(c, f, nActVisPureX, nActVisPureY, nActVisCross0, nActVisCross1, tempVis)
    #endif
    {
        #ifdef _OPENMP
            #pragma omp for schedule(OMP_SCHEDULER)
        #endif
        for(bl=0; bl<nBL; bl++) {
            nActVisPureX = 0;
            nActVisPureY = 0;
            nActVisCross0 = 0;
            nActVisCross1 = 0;
            for(f=0; f<nFFT; f++) {
                nActVisPureX  += (long) (*(validX + mapper[2*bl]*nFFT + f) & *(validX + mapper[2*bl+1]*nFFT + f));
                nActVisPureY  += (long) (*(validY + mapper[2*bl]*nFFT + f) & *(validY + mapper[2*bl+1]*nFFT + f));
                nActVisCross0 += (long) (*(validX + mapper[2*bl]*nFFT + f) & *(validY + mapper[2*bl+1]*nFFT + f));
                nActVisCross1 += (long) (*(validY + mapper[2*bl]*nFFT + f) & *(validX + mapper[2*bl+1]*nFFT + f));
            }
            
            for(c=0; c<nChan; c++) {
                // XX
                blas_dotc_sub(nFFT, (dataX + scale*mapper[2*bl+1]*nChan*nFFT + scale*c*nFFT), 1, (dataX + scale*mapper[2*bl]*nChan*nFFT + scale*c*nFFT), 1, &tempVis);
                *(dataA + 0*nBL*nChan + bl*nChan + c) = tempVis / (float) nActVisPureX;
                
                // XY
                blas_dotc_sub(nFFT, (dataY + scale*mapper[2*bl+1]*nChan*nFFT + scale*c*nFFT), 1, (dataX + scale*mapper[2*bl]*nChan*nFFT + scale*c*nFFT), 1, &tempVis);
                *(dataA + 1*nBL*nChan + bl*nChan + c) = tempVis / (float) nActVisCross0;
                
                // YX
                blas_dotc_sub(nFFT, (dataX + scale*mapper[2*bl+1]*nChan*nFFT + scale*c*nFFT), 1, (dataY + scale*mapper[2*bl]*nChan*nFFT + scale*c*nFFT), 1, &tempVis);
                *(dataA + 2*nBL*nChan + bl*nChan + c) = tempVis / (float) nActVisCross1;
                
                // YY
                blas_dotc_sub(nFFT, (dataY + scale*mapper[2*bl+1]*nChan*nFFT + scale*c*nFFT), 1, (dataY + scale*mapper[2*bl]*nChan*nFFT + scale*c*nFFT), 1, &tempVis);
                *(dataA + 3*nBL*nChan + bl*nChan + c) = tempVis / (float) nActVisPureY;
            }
        }
    }
    
    aligned64_free(mapper);
    
    Py_END_ALLOW_THREADS
    
}


#endif // LSL_HAVE_OPENBLAS


static PyObject *XEngine2(PyObject *self, PyObject *args) {
    PyObject *signals1, *signals2, *sigValid1, *sigValid2, *output;
    PyArrayObject *data1=NULL, *data2=NULL, *valid1=NULL, *valid2=NULL, *vis=NULL;
    long nStand, nChan, nFFT, nBL;	

    if(!PyArg_ParseTuple(args, "OOOO", &signals1, &signals2, &sigValid1, &sigValid2)) {
        PyErr_Format(PyExc_RuntimeError, "Invalid parameters");
        goto fail;
    }

    // Bring the data into C and make it usable
    data1 = (PyArrayObject *) PyArray_ContiguousFromObject(signals1, 
                                                        PyArray_TYPE((PyArrayObject *) signals1), 
                                                        3, 4);
    data2 = (PyArrayObject *) PyArray_ContiguousFromObject(signals2, 
                                                        PyArray_TYPE((PyArrayObject *) signals1), 
                                                        3, 4);
    valid1 = (PyArrayObject *) PyArray_ContiguousFromObject(sigValid1, NPY_UINT8, 2, 2);
    valid2 = (PyArrayObject *) PyArray_ContiguousFromObject(sigValid2, NPY_UINT8, 2, 2);
    if( data1 == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals1 array as a 3-D array");
        goto fail;
    }
    if( data2 == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signals2 array as a 3-D array");
        goto fail;
    }
    if( valid1 == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input sigValid1 array to 2-D uint8");
        goto fail;
    }
    if( valid2 == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input sigValid2 array to 2-D uint8");
        goto fail;
    }
    
    // Get channel count and number of FFTs stored
    nStand = (long) PyArray_DIM(data1, 0);
    nChan = (long) PyArray_DIM(data1, 1);
    nFFT = (long) PyArray_DIM(data1, 2);
    nBL = (nStand+1)*nStand/2;

    // Validate the other input arrays against signals1
    if( PyArray_DIM(data2, 0) != nStand || PyArray_DIM(data2, 1) != nChan || PyArray_DIM(data2, 2) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "signals1 and signals2 have different dimensions");
        goto fail;
    }
    if( PyArray_DIM(valid1, 0) != nStand || PyArray_DIM(valid1, 1) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "sigValid1 dimensions do not match signals1");
        goto fail;
    }
    if( PyArray_DIM(valid2, 0) != nStand || PyArray_DIM(valid2, 1) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "sigValid2 dimensions do not match signals1");
        goto fail;
    }

    // Create the output visibility array and fill with zeros
    npy_intp dims[2];
    dims[0] = (npy_intp) nBL;
    dims[1] = (npy_intp) nChan;
    vis = (PyArrayObject*) PyArray_ZEROS(2, dims, NPY_COMPLEX64, 0);
    if(vis == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create output array");
        goto fail;
    }
    
    #define LAUNCH_XENGINE_TWO(IterType) \
        compute_xengine_two<IterType>(nStand, nChan, nFFT, nBL, \
                                      (IterType *) PyArray_DATA(data1), \
                                      (IterType *) PyArray_DATA(data2), \
                                      (unsigned char *) PyArray_DATA(valid1), \
                                      (unsigned char *) PyArray_DATA(valid2), \
                                      (Complex32 *) PyArray_DATA(vis))
    
    switch( PyArray_LSL_TYPE(data1, 3) ){
        case( LSL_CI8        ): LAUNCH_XENGINE_TWO(int8_t); break;
        case( NPY_COMPLEX64  ): LAUNCH_XENGINE_TWO(Complex32); break;
        case( NPY_COMPLEX128 ): LAUNCH_XENGINE_TWO(Complex64); break;
        default: PyErr_Format(PyExc_RuntimeError, "Unsupport input data type"); goto fail;
    }
    
    #undef LAUNCH_XENGINE_TWO
    
    output = Py_BuildValue("O", PyArray_Return(vis));
    
    Py_XDECREF(data1);
    Py_XDECREF(data2);
    Py_XDECREF(valid1);
    Py_XDECREF(valid2);
    Py_XDECREF(vis);
    
    return output;
    
fail:
    Py_XDECREF(data1);
    Py_XDECREF(data2);
    Py_XDECREF(valid1);
    Py_XDECREF(valid2);
    Py_XDECREF(vis);
    
    return NULL;
}

PyDoc_STRVAR(XEngine2_doc, \
"Perform all XMACs for a data stream out of the F engine using OpenMP.\n\
\n\
.. versionchanged:: 0.5\n\
\tThe second signal is not longer input as a conjugated array.  Rather\n\
\tthe conjucation is performed as part of the cross-correlation.\n\
\n\
Input arguments are:\n\
 * fsignals1: 3-D numpy.complex64 (stand by channels by FFT_set) array of FFTd\n\
              data from an F engine.\n\
 * fsignals2: 3-D numpy.complex64 (stand by channels by FFT_set) array of\n\
              FFTd data from an F engine.\n\
 * sigValid1: 1-D numpy.uint8 (FFT_set) array of whether or not the FFT_set is\n\
              valid (1) or not (0) for the first signal.\n\
 * sigValid2: 1-D numpy.uint8 (FFT_set) array of whether or not the FFT_set is\n\
              valid (1) or not (0) for the second signal.\n\
\n\
Ouputs:\n\
 * visibility: 2-D numpy.complex64 (baseline by channel) array of cross-\n\
               correlated and averaged visibility data.\n\
");


static PyObject *XEngine3(PyObject *self, PyObject *args) {
    PyObject *signalsX, *signalsY, *sigValidX, *sigValidY, *output;
    PyArrayObject *dataX=NULL, *dataY=NULL, *validX=NULL, *validY=NULL, *vis=NULL;
    long nStand, nChan, nFFT, nBL;	

    if(!PyArg_ParseTuple(args, "OOOO", &signalsX, &signalsY, &sigValidX, &sigValidY)) {
        PyErr_Format(PyExc_RuntimeError, "Invalid parameters");
        goto fail;
    }

    // Bring the data into C and make it usable
    dataX = (PyArrayObject *) PyArray_ContiguousFromObject(signalsX, 
                                                        PyArray_TYPE((PyArrayObject *) signalsX), 
                                                        3, 4);
    dataY = (PyArrayObject *) PyArray_ContiguousFromObject(signalsY, 
                                                        PyArray_TYPE((PyArrayObject *) signalsX), 
                                                        3, 4);
    validX = (PyArrayObject *) PyArray_ContiguousFromObject(sigValidX, NPY_UINT8, 2, 2);
    validY = (PyArrayObject *) PyArray_ContiguousFromObject(sigValidY, NPY_UINT8, 2, 2);
    if( dataX == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signalsX array as a 3-D array");
        goto fail;
    }
    if( dataY == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input signalsY array as a 3-D array");
        goto fail;
    }
    if( validX == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input sigValidX array to 2-D uint8");
        goto fail;
    }
    if( validY == NULL ) {
        PyErr_Format(PyExc_RuntimeError, "Cannot cast input sigValidY array to 2-D uint8");
        goto fail;
    }
    
    // Get channel count and number of FFTs stored
    nStand = (long) PyArray_DIM(dataX, 0);
    nChan = (long) PyArray_DIM(dataX, 1);
    nFFT = (long) PyArray_DIM(dataX, 2);
    nBL = (nStand+1)*nStand/2;

    // Validate the other input arrays against signalsX
    if( PyArray_DIM(dataY, 0) != nStand || PyArray_DIM(dataY, 1) != nChan || PyArray_DIM(dataY, 2) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "signalsX and signalsY have different dimensions");
        goto fail;
    }
    if( PyArray_DIM(validX, 0) != nStand || PyArray_DIM(validX, 1) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "sigValidX dimensions do not match signalsX");
        goto fail;
    }
    if( PyArray_DIM(validY, 0) != nStand || PyArray_DIM(validY, 1) != nFFT ) {
        PyErr_Format(PyExc_RuntimeError, "sigValidY dimensions do not match signalsX");
        goto fail;
    }

    // Create the output visibility array and fill with zeros
    npy_intp dims[3];
    dims[0] = (npy_intp) 4;
    dims[1] = (npy_intp) nBL;
    dims[2] = (npy_intp) nChan;
    vis = (PyArrayObject*) PyArray_ZEROS(3, dims, NPY_COMPLEX64, 0);
    if(vis == NULL) {
        PyErr_Format(PyExc_MemoryError, "Cannot create output array");
        goto fail;
    }
    
    #define LAUNCH_XENGINE_THREE(IterType) \
        compute_xengine_three<IterType>(nStand, nChan, nFFT, nBL, \
                                        (IterType *) PyArray_DATA(dataX), \
                                        (IterType *) PyArray_DATA(dataY), \
                                        (unsigned char *) PyArray_DATA(validX), \
                                        (unsigned char *) PyArray_DATA(validY), \
                                        (Complex32 *) PyArray_DATA(vis))
    
    switch( PyArray_LSL_TYPE(dataX, 3) ){
        case( LSL_CI8        ): LAUNCH_XENGINE_THREE(int8_t); break;
        case( NPY_COMPLEX64  ): LAUNCH_XENGINE_THREE(Complex32); break;
        case( NPY_COMPLEX128 ): LAUNCH_XENGINE_THREE(Complex64); break;
        default: PyErr_Format(PyExc_RuntimeError, "Unsupport input data type"); goto fail;
    }
    
    #undef LAUNCH_XENGINE_THREE
    
    output = Py_BuildValue("O", PyArray_Return(vis));
    
    Py_XDECREF(dataX);
    Py_XDECREF(dataY);
    Py_XDECREF(validX);
    Py_XDECREF(validY);
    Py_XDECREF(vis);

    return output;
    
fail:
    Py_XDECREF(dataX);
    Py_XDECREF(dataY);
    Py_XDECREF(validX);
    Py_XDECREF(validY);
    Py_XDECREF(vis);
    
    return NULL;
}

PyDoc_STRVAR(XEngine3_doc, \
"Perform all XMACs for a data stream out of the F engine using OpenMP that\n\
creates the four linear polarization products\n\
\n\
.. versionadded:: 1.1.2\n\
\n\
Input arguments are:\n\
 * fsignals1: 3-D numpy.complex64 (stand by channels by FFT_set) array of FFTd\n\
              data from an F engine.\n\
 * fsignals2: 3-D numpy.complex64 (stand by channels by FFT_set) array of FFTd\n\
              data from an F engine.\n\
 * sigValid1: 1-D numpy.uint8 (FFT_set) array of whether or not the FFT_set is\n\
              valid (1) or not (0) for the first signal.\n\
 * sigValid2: 1-D numpy.uint8 (FFT_set) array of whether or not the FFT_set is\n\
              valid (1) or not (0) for the second signal.\n\
\n\
Ouputs:\n\
 * visibility: 3-D numpy.complex64 (Stokes parameter (XX,XY,YX,YY) by baseline by\n\
               channel) array of cross-correlated and averaged visibility data.\n\
");


/*
Module Setup - Function Definitions and Documentation
*/

static PyMethodDef correlator_methods[] = {
    {"FEngine",   (PyCFunction) FEngine,   METH_VARARGS|METH_KEYWORDS, FEngine_doc  },  
    {"PFBEngine", (PyCFunction) PFBEngine, METH_VARARGS|METH_KEYWORDS, PFBEngine_doc}, 
    {"XEngine2",  (PyCFunction) XEngine2,  METH_VARARGS,               XEngine2_doc }, 
    {"XEngine3",  (PyCFunction) XEngine3,  METH_VARARGS,               XEngine3_doc }, 
    {NULL,        NULL,                    0,                          NULL         }
};

PyDoc_STRVAR(correlator_doc, \
"C-based F and X engines for the LWA software FX correlator.  These function\n\
are meant to provide an alternative to the lsl.correlator.fx.correlate function and \n\
provide a much-needed speed boost to cross-correlation.\n\
\n\
The function defined in this module are:\n\
 * FEngine - F-engine for computing a series of overlapped Fourier transforms with\n\
             delay corrections for a real-valued (TBW) or complex valued (TBN or DRX)\n\
             signals from a collection of stands all at once.\n\
 * PFBEngine - Similar to FEngine, but using a 4-tap + Hanning windowed polyphase\n\
               filter bank.\n\
 * XEngine2 - Cross multiply a single polarization stream created by FEngine or\n\
              PFBEngine\n\
 * XEngine3 - Similar to XEngine2, but works with all linear polarization products at\n\
              once.\n\
\n\
See the inidividual functions for more details.");


/*
Module Setup - Initialization
*/

static int correlator_exec(PyObject *module) {
    import_array1(-1);
    
    // Version and revision information
    PyModule_AddObject(module, "__version__", PyUnicode_FromString("0.8"));
    
    // Function listings
    PyObject* all = PyList_New(0);
    PyList_Append(all, PyUnicode_FromString("FEngine"));
    PyList_Append(all, PyUnicode_FromString("PFBEngine"));
    PyList_Append(all, PyUnicode_FromString("XEngine2"));
    PyList_Append(all, PyUnicode_FromString("XEngine3"));
    PyModule_AddObject(module, "__all__", all);
    
    // LSL FFTW Wisdom
    PyObject* pModule = PyImport_ImportModule("lsl.common.paths");
    if( pModule != NULL ) {
        PyObject* pDataPath = PyObject_GetAttrString(pModule, "WISDOM");
        if( pDataPath != NULL ) {
            const char* pathname = PyUnicode_AsUTF8(pDataPath);
            char* filename = (char*) malloc(strlen(pathname)+strlen("/fftwf_wisdom.txt")+1);
            if( filename != NULL ) {
                strcpy(filename, pathname);
                strcat(filename, "/fftwf_wisdom.txt");
                
                read_wisdom(filename, module);
                
                free(filename);
            }
        }
        Py_XDECREF(pDataPath);
    } else {
      PyErr_Warn(PyExc_RuntimeWarning, "Cannot load the LSL FFTWF wisdom");
    }
    Py_XDECREF(pModule);
    return 0;
}

static PyModuleDef_Slot correlator_slots[] = {
    {Py_mod_exec, (void *)&correlator_exec},
    {0,           NULL}
};

static PyModuleDef correlator_def = {
    PyModuleDef_HEAD_INIT,    /* m_base */
    "_core",                  /* m_name */
    correlator_doc,           /* m_doc */
    0,                        /* m_size */
    correlator_methods,       /* m_methods */
    correlator_slots,         /* m_slots */
    NULL,                     /* m_traverse */
    NULL,                     /* m_clear */
    NULL,                     /* m_free */
};

PyMODINIT_FUNC PyInit__core(void) {
    return PyModuleDef_Init(&correlator_def);
}
