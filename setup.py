
import os
import sys
import glob
import logging
import tempfile
import subprocess

from setuptools import setup, Distribution, Extension, find_namespace_packages
try:
    from setuptools.command.build import build
except ImportError:
    from distutils.command.build import build
from setuptools.command.build_ext import build_ext

log = logging.getLogger('__main__')

try:
    import numpy
except Exception as e:
    raise RuntimeError(f"numpy is required to run setup.py: {str(e)}")


def get_version():
    """Read the VERSION file and return the version number as a string."""

    with open('VERSION', 'r') as fh:
        version = fh.read().strip()
    return version


def get_description(filename):
    """Read in a README-type file and return the contents of the DESCRIPTION
    section."""

    desc = ''
    with open(filename, 'r') as fh:
        lines = fh.readlines()
        
    inDescription = False
    for line in lines:
        if line.find('DESCRIPTION') == 0:
            inDescription = True
            continue
        if line.find('REQUIREMENTS') == 0:
            inDescription = False
            break
        if inDescription:
            if line[:3] == '---':
                continue
            desc = ''.join([desc, line])

    return desc


def get_openmp():
    """Try to compile/link an example program to check for OpenMP support.
    
    Based on:
     1) http://stackoverflow.com/questions/16549893/programatically-testing-for-openmp-support-from-a-python-setup-script
     2) https://github.com/lpsinger/healpy/blob/6c3aae58b5f3281e260ef7adce17b1ffc68016f0/setup.py
     3) https://github.com/pypa/setuptools/issues/2806#issuecomment-961805789
    """
    
    d = Distribution()
    b = d.get_command_obj('build_ext')
    b.finalize_options()
    b.extensions = [Extension('test', ['test.c'])]
    b.build_extensions = lambda: None
    b.run()
    
    # Compiler selection/specific paths
    cc = b.compiler
    is_gcc = (os.path.basename(cc.compiler[0]).find('gcc') != -1)
    is_clang = (os.path.basename(cc.compiler[0]).find('clang') != -1)
    ipath = ''
    lpath = ''
    if is_clang:
        # Crude fix for clang + homebrew
        try:
            _ipath = subprocess.check_output(['find', '/opt/homebrew/Cellar/libomp', '-name', 'omp.h'])
            if _ipath != b'':
                ipath = os.path.dirname(_ipath.decode())
        except subprocess.CalledProcessError:
            pass
        try:
            _lpath = subprocess.check_output(['find', '/opt/homebrew/Cellar/libomp', '-name', 'libomp.a'])
            if _lpath != b'':
                lpath = os.path.dirname(_lpath.decode())
        except subprocess.CalledProcessError:
            pass
            
    # Compiler and linker flags
    outCFLAGS = []
    outLIBS = []
    if is_clang:
        if ipath != '':
            outCFLAGS.append( '-I'+ipath )
        outCFLAGS.append( '-Xclang' )
    outCFLAGS.append( '-fopenmp' )
    if is_gcc:
        outLIBS.append( '-lgomp' )
    elif is_clang:
        if lpath != '':
            outLIBS.append( '-L'+lpath )
        outLIBS.append( '-lomp' )
        
    curdir = os.getcwd()
    with tempfile.TemporaryDirectory() as tmpdir:
        os.chdir(tmpdir)
        
        with open('test.c', 'w') as fh:
            fh.write(r"""#include <omp.h>
#include <stdio.h>
int main(void) {
#pragma omp parallel
printf("Hello from thread %d, nthreads %d\n", omp_get_thread_num(), omp_get_num_threads());
return 0;
}
""")
            
        try:
            cc.compile(['test.c'], extra_postargs=outCFLAGS)
            cc.link_executable(['test.o'], 'test', extra_postargs=outLIBS)
        except Exception as e:
            print(f"WARNING:  OpenMP does not appear to be supported by {cc.compiler[0]}, disabling")
            print(f"WARNING: {str(e)}")
            outCFLAGS = []
            outLIBS = []
            
        os.chdir(curdir)
        
    return outCFLAGS, outLIBS


def get_gsl():
    """Use pkg-config (if installed) to figure out the C flags and linker flags
    needed to compile a C program with GSL.  If GSL cannot be found via
    pkg-config, some 'sane' values are returned."""
    
    try:
        subprocess.check_call(['pkg-config', 'gsl', '--exists'])
        
        p = subprocess.Popen(['pkg-config', 'gsl', '--modversion'], stdout=subprocess.PIPE)
        outVersion = p.communicate()[0].decode()
        outVersion = outVersion.rstrip().split()
        
        p = subprocess.Popen(['pkg-config', 'gsl', '--cflags'], stdout=subprocess.PIPE)
        outCFLAGS = p.communicate()[0].decode()
        outCFLAGS = outCFLAGS.rstrip().split()
        try:
            outCFLAGS = [str(v, 'utf-8') for v in outCFLAGS]
        except TypeError:
            pass
        
        p = subprocess.Popen(['pkg-config', 'gsl', '--libs'], stdout=subprocess.PIPE)
        outLIBS = p.communicate()[0].decode()
        outLIBS = outLIBS.rstrip().split()
        try:
            outLIBS = [str(v, 'utf-8') for v in outLIBS]
        except TypeError:
            pass
            
        if len(outVersion) > 0:
            print("Found GSL, version %s" % outVersion[0])
            
    except (OSError, subprocess.CalledProcessError):
        print("WARNING:  GSL cannot be found, using defaults")
        outCFLAGS = []
        outLIBS = ['-lgsl', '-lm']
        
    return outCFLAGS, outLIBS


def get_fftw(prefix=None):
    """Use pkg-config (if installed) to figure out the C flags and linker flags
    needed to compile a C program with single precision FFTW3 and then verify
    that they work.  If FFTW3 cannot be found via pkg-config, some 'sane' values
    are tried."""
    
    if prefix is not None:
        outCFLAGS = [f"-I{prefix}/include",]
        outLIBS = [f"-L{prefix}/lib", '-lfftw3f', '-lm']
    else:
        try:
            subprocess.check_call(['pkg-config', 'fftw3f', '--exists'])
            
            p = subprocess.Popen(['pkg-config', 'fftw3f', '--modversion'], stdout=subprocess.PIPE)
            outVersion = p.communicate()[0].decode()
            outVersion = outVersion.strip().split()
            
            p = subprocess.Popen(['pkg-config', 'fftw3f', '--cflags'], stdout=subprocess.PIPE)
            outCFLAGS = p.communicate()[0].decode()
            outCFLAGS = outCFLAGS.rstrip().split()
            
            p = subprocess.Popen(['pkg-config', 'fftw3f', '--libs'], stdout=subprocess.PIPE)
            outLIBS = p.communicate()[0].decode()
            outLIBS = outLIBS.rstrip().split()
            
            if len(outVersion) > 0:
                print(f"Found FFTW3, version {outVersion[0]}")
                
        except (OSError, subprocess.CalledProcessError):
            print("WARNING:  single precision FFTW3 cannot be found, using defaults")
            outCFLAGS = []
            outLIBS = ['-lfftw3f', '-lm']
            
    d = Distribution()
    b = d.get_command_obj('build_ext')
    b.finalize_options()
    b.extensions = [Extension('test', ['test.c'])]
    b.build_extensions = lambda: None
    b.run()
    cc = b.compiler
    
    curdir = os.getcwd()
    with tempfile.TemporaryDirectory() as tmpdir:
        os.chdir(tmpdir)
        
        with open('test.c', 'w') as fh:
            fh.write(r"""#include <fftw3.h>
int main(void) {
float *in = (float*) fftwf_malloc(sizeof(float) * 16);
fftwf_complex *out = (fftwf_complex*) fftwf_malloc(sizeof(fftwf_complex) * 9);
fftwf_plan p = fftwf_plan_dft_r2c_1d(16, in, out, FFTW_ESTIMATE);
fftwf_destroy_plan(p);
fftwf_free(in);
fftwf_free(out);
return 0;
}
""")
            
        try:
            cc.compile(['test.c'], extra_postargs=outCFLAGS)
            cc.link_executable(['test.o'], 'test', extra_postargs=outLIBS)
            subprocess.check_call(['./test'])
        except Exception as e:
            os.chdir(curdir)
            raise RuntimeError("LSL requires single precision FFTW3 (libfftw3f) but it could not be used with "
                               f"CFLAGS='{' '.join(outCFLAGS)}' and LIBS='{' '.join(outLIBS)}'.  Some FFTW3 "
                               "installs only include double precision - install one built with single "
                               "precision support or point --with-fftw/WITH_FFTW at one: "
                               f"{str(e)}")
            
        os.chdir(curdir)
        
    return outCFLAGS, outLIBS


def get_openblas(prefix=None):
    """Use pkg-config (if installed) to figure out the C flags and linker flags
    needed to compile a C program with OpenBLAS and then verify that they work.
    If OpenBLAS cannot be found or does not work, empty lists are returned and
    the X engines fall back to their built-in loops."""
    
    if prefix is not None:
        outCFLAGS = [f"-I{prefix}/include",]
        outLIBS = [f"-L{prefix}/lib", '-lopenblas']
    else:
        try:
            subprocess.check_call(['pkg-config', 'openblas', '--exists'])
            
            p = subprocess.Popen(['pkg-config', 'openblas', '--cflags'], stdout=subprocess.PIPE)
            outCFLAGS = p.communicate()[0].decode()
            outCFLAGS = outCFLAGS.rstrip().split()
            
            p = subprocess.Popen(['pkg-config', 'openblas', '--libs'], stdout=subprocess.PIPE)
            outLIBS = p.communicate()[0].decode()
            outLIBS = outLIBS.rstrip().split()
            
        except (OSError, subprocess.CalledProcessError):
            print("WARNING:  OpenBLAS cannot be found, using the built-in X engines")
            return [], []
            
    d = Distribution()
    b = d.get_command_obj('build_ext')
    b.finalize_options()
    b.extensions = [Extension('test', ['test.c'])]
    b.build_extensions = lambda: None
    b.run()
    cc = b.compiler
    
    curdir = os.getcwd()
    with tempfile.TemporaryDirectory() as tmpdir:
        os.chdir(tmpdir)
        
        with open('test.c', 'w') as fh:
            fh.write(r"""#include <cblas.h>
#include <stdio.h>
int main(void) {
float a[4] = {1, 2, 3, 4}, c[4] = {0, 0, 0, 0}, one[2] = {1, 0}, zero[2] = {0, 0};
cblas_cgemm(CblasRowMajor, CblasNoTrans, CblasConjTrans, 1, 1, 2, one, a, 2, a, 2, zero, c, 1);
printf("%s with %d threads: %.1f\n", openblas_get_config(), openblas_get_num_threads(), c[0]);
return 0;
}
""")
            
        try:
            cc.compile(['test.c'], extra_postargs=outCFLAGS)
            cc.link_executable(['test.o'], 'test', extra_postargs=outLIBS)
            print(f"Found OpenBLAS, {subprocess.check_output(['./test']).decode().strip()}")
            outCFLAGS = outCFLAGS + ['-DLSL_HAVE_OPENBLAS',]
        except Exception as e:
            print("WARNING:  OpenBLAS does not appear to be usable, using the built-in X engines")
            print(f"WARNING: {str(e)}")
            outCFLAGS = []
            outLIBS = []
            
        os.chdir(curdir)
        
    return outCFLAGS, outLIBS


def write_version_info():
    """Write the version info to a module in LSL."""
    
    lslVersion = get_version()
    shortVersion = '.'.join(lslVersion.split('.')[:2])
    
    contents = f"""# This file is automatically generated by setup.py

import os
import glob
import hashlib

def _get_md5(filename, blockSize=262144):
    with open(filename, 'rb') as fh:
        m = hashlib.md5()
        while True:
            block = fh.read(blockSize)
            if len(block) == 0:
                break
            m.update(block)
            
    return m.hexdigest()

def get_fingerprint():
    \"\"\"
    Return a 'fingerprint' of the current LSL module state that is useful for
    tracking if the module has changed.
    \"\"\"
    
    filenames = []
    for ext in ('.py', '.so'):
        filenames.extend( glob.glob(os.path.join(os.path.dirname(__file__), f"*{{ext}}")) )
        filenames.extend( glob.glob(os.path.join(os.path.dirname(__file__), '*', f"*{{ext}}")) )
        
    m = hashlib.md5()
    for filename in filenames:
        m.update(_get_md5(filename).encode())
    return m.hexdigest()

version = '{lslVersion}'
full_version = '{lslVersion}'
short_version = '{shortVersion}'

"""
    
    with open('lsl/version/__init__.py', 'w') as fh:
        fh.write(contents)
        
    return True


# Get the FFTW3 flags/libs and manipulate the flags and libraries for 
# correlator._core appropriately.  This will, hopefully, fix the build
# problems on Mac
class lsl_build(build):
    user_options = build.user_options \
                   + [('with-gsl=', None, 'Installation path for GSL'),] \
                   + [('with-fftw=', None, 'Installation path for single precision FFTW3'),] \
                   + [('with-openblas=', None, 'Installation path for OpenBLAS, or "no" to disable'),]
                   
    
    def initialize_options(self, *args, **kwargs):
        build.initialize_options(self, *args, **kwargs)
        self.with_gsl = None
        self.with_fftw = None
        self.with_openblas = None
        
    def finalize_options(self, *args, **kwargs):
        build.finalize_options(self, *args, **kwargs)
        
        if self.distribution.has_ext_modules():
            ## Grab the 'build_ext' command
            beco = self.distribution.get_command_obj('build_ext')
            
            ## Grab the GSL flags
            if os.getenv('WITH_GSL', None) is not None:
                self.with_gsl = os.getenv('WITH_GSL')
            if self.with_gsl is not None:
                beco.with_gsl = self.with_gsl
            
            ## Grab the FFTW flags
            if os.getenv('WITH_FFTW', None) is not None:
                self.with_fftw = os.getenv('WITH_FFTW')
            if self.with_fftw is not None:
                beco.with_fftw = self.with_fftw
                
            ## Grab the OpenBLAS flags
            if os.getenv('WITH_OPENBLAS', None) is not None:
                self.with_openblas = os.getenv('WITH_OPENBLAS')
            if self.with_openblas is not None:
                beco.with_openblas = self.with_openblas


class lsl_build_ext(build_ext):
    user_options = build_ext.user_options \
                   + [('with-gsl=', None, 'Installation path for GSL'),] \
                   + [('with-fftw=', None, 'Installation path for single precision FFTW3'),] \
                   + [('with-openblas=', None, 'Installation path for OpenBLAS, or "no" to disable'),]
    
    def initialize_options(self, *args, **kwargs):
        build_ext.initialize_options(self, *args, **kwargs)
        self.with_gsl = None
        self.with_fftw = None
        self.with_openblas = None
        
    def finalize_options(self, *args, **kwargs):
        build_ext.finalize_options(self, *args, **kwargs)
        self.verbose = True
        
        ## Grab the OpenMP flags
        openmpFlags, openmpLibs = get_openmp()
        
        ## Grab the GSL flags
        if os.getenv('WITH_GSL', None) is not None:
            self.with_gsl = os.getenv('WITH_GSL')
        if self.with_gsl is not None:
            gslFlags = ['-I%s/include' % self.with_gsl,]
            gslLibs = ['-L%s/lib' % self.with_gsl, '-lgsl']
        else:
            gslFlags, gslLibs = get_gsl()
        
        ## Grab the FFTW flags
        if os.getenv('WITH_FFTW', None) is not None:
            self.with_fftw = os.getenv('WITH_FFTW')
        fftwFlags, fftwLibs = get_fftw(prefix=self.with_fftw)
            
        ## Grab the OpenBLAS flags
        if os.getenv('WITH_OPENBLAS', None) is not None:
            self.with_openblas = os.getenv('WITH_OPENBLAS')
        if self.with_openblas in ('no', 'No', 'NO', '0', 'false', 'False'):
            openblasFlags, openblasLibs = [], []
        else:
            openblasFlags, openblasLibs = get_openblas(prefix=self.with_openblas)
            
        ## If we have OpenBLAS, use it for GSL's CBLAS too and make sure it
        ## comes first so that its cblas_* symbols are the ones that get used
        if len(openblasLibs) > 0:
            gslLibs = [lf for lf in gslLibs if lf != '-lgslcblas']
            
        ## Update the extensions with the additional compilier/linker flags
        cflags, ldflags = [], []
        for cf in (openmpFlags, openblasFlags, gslFlags, fftwFlags):
            cflags.extend(cf)
        for lf in (openmpLibs, openblasLibs, gslLibs, fftwLibs):
            ldflags.extend( lf )
        for ext in self.extensions:
            ext.extra_compile_args = ext.extra_compile_args.copy()
            ext.extra_compile_args.extend(cflags)
            ext.extra_link_args = ext.extra_link_args.copy()
            ext.extra_link_args.extend(ldflags)
            
        ## HACK: Update the log verbosity - for some reason this gets set to 
        ##       WARN when I replace build_ext
        try:
            log.setLevel(min([logging.INFO, log.level]))
        except AttributeError:
            pass


coreExtraFlags = ['-DNPY_NO_DEPRECATED_API=NPY_1_7_API_VERSION', '--std=c++11']
coreExtraLibs = []


# Create the list of extension modules.  We do this here so that we can turn 
# off the DRSU direct module for non-linux system
ExtensionModules = [Extension('reader._gofast', ['lsl/reader/gofast.cpp', 'lsl/reader/drx.cpp', 'lsl/reader/drx8.cpp', 'lsl/reader/drspec.cpp', 'lsl/reader/vdif.cpp', 'lsl/reader/cor.cpp', 'lsl/reader/tbx.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs),
            Extension('correlator._spec', ['lsl/correlator/spec.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), 
            Extension('correlator._stokes', ['lsl/correlator/stokes.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs),
            Extension('correlator._core', ['lsl/correlator/core.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), 
            Extension('imaging._gridder', ['lsl/imaging/gridder.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), 
            Extension('misc._beamformer', ['lsl/misc/beamformer.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), 
            Extension('sim._simfast', ['lsl/sim/simfast.cpp'], include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), 
            Extension('misc._wisdom', ['lsl/misc/wisdom.cpp'],include_dirs=[numpy.get_include()], libraries=['m'], extra_compile_args=coreExtraFlags, extra_link_args=coreExtraLibs), ]

# Update the version information
write_version_info()

setup(
    cmdclass = {'build': lsl_build, 'build_ext': lsl_build_ext}, 
    name = "lsl", 
    version = get_version(), 
    description = "LWA Software Library", 
    author = "Jayce Dowell", 
    author_email = "jdowell@unm.edu", 
    url = "https://github.com/lwa-project/lsl", 
    long_description = get_description('README.md'), 
    license = 'GPL',
    classifiers = ['Development Status :: 5 - Production/Stable',
                   'Intended Audience :: Developers',
                   'Intended Audience :: Science/Research',
                   'License :: OSI Approved :: GNU General Public License (GPL)',
                   'Topic :: Scientific/Engineering :: Astronomy',
                   'Programming Language :: Python :: 3',
                   'Programming Language :: Python :: 3.8',
                   'Programming Language :: Python :: 3.9',
                   'Programming Language :: Python :: 3.10',
                   'Programming Language :: Python :: 3.11',
                   'Programming Language :: Python :: 3.12',
                   'Operating System :: MacOS :: MacOS X',
                   'Operating System :: POSIX :: Linux'],
    packages = find_namespace_packages(), 
    scripts = glob.glob('scripts/*.py'), 
    python_requires='>=3.8', 
    setup_requires = ['numpy>=1.7'], 
    install_requires = ['astropy>=5.2', 'jplephem', 'healpy', 'h5py', 'numpy>=1.7', 'scipy>=0.19', 'ephem>=3.7.5.3', 'aipy>=3.0.1', 'backports.zoneinfo; python_version<"3.9"'],
    include_package_data = True,  
    ext_package = 'lsl', 
    ext_modules = ExtensionModules,
    zip_safe = False,  
    test_suite = "tests"
) 
