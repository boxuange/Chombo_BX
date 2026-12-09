# Chombo_BX

Chombo_BX is a Chombo 3.2 derivative for cell-centred finite-difference
evolutions on the two-dimensional Cartoon grid. It transfers **point
values** between adaptive mesh refinement (AMR) levels. The same
`DIM=2` installation supports the 3+1D, 4+1D, and 5+1D executables of the
boson-star application. [Chombo for GRChombo](https://github.com/GRTLCollaboration/Chombo) · [Boson-star application](https://github.com/boxuange/N-2-cartoon-bosonstar)

## Build Chombo_BX on Linux or an HPC cluster

The MPI build needs GNU Make, a C++14-capable compiler, GNU Fortran, an MPI
C++ wrapper, parallel HDF5, BLAS, LAPACK, Perl, and C shell. On a cluster,
load the compiler, MPI, and HDF5 modules for the target machine before
building the library and the application. Use one consistent toolchain for
both builds.

From a directory where you keep your source checkouts, clone the library.

~~~bash
workspace=$PWD
git clone git@github.com:boxuange/Chombo_BX.git "$workspace/Chombo_BX"
cd "$workspace/Chombo_BX"
~~~

Create `lib/mk/Make.defs.local` for your machine. The following configuration
uses the system GNU, Open MPI, and parallel HDF5 installations on Ubuntu
24.04. Adapt the compiler names and HDF5 include and library paths for your
cluster. [Chombo configuration template](lib/mk/Make.defs.local.template)

~~~make
DIM ?= 2
PRECISION = DOUBLE
DEBUG = FALSE
OPT = TRUE
USE_64 = TRUE
NAMESPACE = TRUE

CXX = g++
FC = gfortran
MPI = TRUE
MPICXX = mpicxx
OPENMPCC = TRUE

USE_HDF = TRUE
HDFMPIINCFLAGS = -I/usr/include/hdf5/openmpi
HDFMPILIBFLAGS = -L/usr/lib/x86_64-linux-gnu/hdf5/openmpi -lhdf5 -lz
HDFINCFLAGS = $(HDFMPIINCFLAGS)
HDFLIBFLAGS = $(HDFMPILIBFLAGS)

USE_LAPACK = TRUE
syslibflags = -llapack -lblas
~~~

Build the libraries used by the Cartoon evolution.

~~~bash
make -C lib DIM=2 -j8 BaseTools BoxTools AMRTools AMRTimeDependent
~~~

Build Chombo_BX once per toolchain and library configuration. The physical
spatial dimension is selected when compiling the boson-star application.
All three executables use the same two-dimensional Chombo grid and the same
compiled libraries.

## Link the boson-star application

Clone the application alongside Chombo_BX. In its
`Examples/ScalarField_2D/Chombo_BX.local.mk`, set `CHOMBO_BX_HOME` to the
absolute path to `Chombo_BX/lib`. This setting applies to the boson-star
project and lets other projects keep their own Chombo installation.

~~~bash
git clone git@github.com:boxuange/N-2-cartoon-bosonstar.git \
    "$workspace/N-2-cartoon-bosonstar-binary"
cd "$workspace/N-2-cartoon-bosonstar-binary"
printf 'CHOMBO_BX_HOME := %s\n' "$workspace/Chombo_BX/lib" \
    > Examples/ScalarField_2D/Chombo_BX.local.mk
make all -j8
~~~

Use the executable whose physical dimension matches the parameter file.
Paths in the table are relative to `Examples/ScalarField_2D`.

| Spacetime | `physical_spacedim` | Executable |
| --- | --- | --- |
| 3+1D | 3 | `.cartoon-build/N3/Main_ScalarField2D_N3.ex` |
| 4+1D | 4 | `.cartoon-build/N4/Main_ScalarField2D_N4.ex` |
| 5+1D | 5 | `.cartoon-build/N5/Main_ScalarField2D_N5.ex` |

The three builds share the same library. `make all -j8 N=5` selects just the
5+1D executable. `make clean` and `make realclean` in the application remove
its generated build products for all dimensions. To stage an executable
that generates a higher-dimensional radial profile, keep its generated
`fshoot` and `single_star.par` beside it. [Application build and run guide](https://github.com/boxuange/N-2-cartoon-bosonstar/blob/b3a0cea30a517521cb58edcd4efe0677cbc0b7fe/README.md)

Build scripts retain their Unix executable modes in Git, so a Linux
checkout can run the build helpers directly.

## Why the original AMR transfers were a poor fit

The Cartoon evolution stores each evolved field as a sample at the cell
centre. The original Chombo fourth-order interpolation stencil constructs
its polynomial moments from **cell averages**. Its arithmetic
fine-to-coarse restriction also averages the child cells. Those operations
are appropriate for cell-average data and change the meaning of a
cell-centre sample when used on point values.

For a one-dimensional illustration, let `h` be the fine-cell spacing and
put the parent-cell centre at `x = 0`. The two child centres are at
`x = ±h/2`. Averaging these point samples gives
`f(0) + h² f''(0)/8 + O(h⁴)`. The leading curvature term is a transfer
error for the desired point value `f(0)`. The corresponding mismatch in
coarse-to-fine interpolation also affects ghost cells next to refinement
interfaces, where the evolution differentiates the reconstructed field.
In the 4+1D test below, the original library produced increasing
full-domain constraint RMS with resolution even when the AMR hierarchy was
held fixed during evolution.

## What Chombo_BX changes

Both changes are selected at compile time for `CH_SPACEDIM == 2`.

| Source file | Operation | Point-value rule |
| --- | --- | --- |
| `FourthOrderInterpStencil.cpp` | Coarse-to-fine prolongation and fine ghost-cell filling | Build the fourth-order polynomial stencil from powers evaluated at coarse and fine cell centres. In units of the coarse spacing, the fine-centre coordinate within a parent is `(i + 0.5)/r - 0.5` for refinement ratio `r`. |
| `CoarseAverage.cpp` | Fine-to-coarse restriction | For arithmetic restriction at 2:1, interpolate at the parent centre with a tensor product of four fine samples in each direction. Use the centred weights `[-1, 9, 9, -1]/16` along each axis where possible. At a patch edge, shift the stencil into valid fine cells. |

The restriction path requires at least four valid cells in each direction.
For other grid dimensions, refinement ratios, averaging modes, and narrow
patches, restriction uses the original averaging rules. In two grid
dimensions, callers of the modified fourth-order stencil use point
prolongation. Other grid dimensions use the original polynomial moments.
The application determines which cells to tag, when to regrid, and which
outer-boundary conditions to apply.
[Prolongation source](lib/src/AMRTools/FourthOrderInterpStencil.cpp) · [Restriction source](lib/src/AMRTools/CoarseAverage.cpp)

A manufactured cubic point-value test measured maximum absolute errors of
`2.93e-14` for prolongation and `8.94e-15` for ghost filling. Restriction
returned the expected values in that test.

## Example results for higher-dimensional boson-star binaries

### Isolating the transfer change in 4+1D

The two runs at each resolution used the same 4+1D application objects and
the same fixed-hierarchy parameters. The trial replaced the two transfer
objects in the link. This comparison isolates the effect of the transfer
rules from changes to the outer boundary and refinement settings. The
columns use the base-grid resolutions `N1 = 64, 128, 256`. Values are
constraint RMS at `t = 8`.

| Region and constraint | Transfers | N1 = 64 | N1 = 128 | N1 = 256 |
| --- | --- | ---: | ---: | ---: |
| Full domain, Hamiltonian | Original Chombo | 5.036e-9 | 6.080e-9 | 6.918e-9 |
| Full domain, Hamiltonian | Point values | 3.898e-9 | 4.323e-9 | 4.142e-9 |
| Full domain, momentum | Original Chombo | 1.656e-9 | 2.320e-9 | 2.999e-9 |
| Full domain, momentum | Point values | 5.816e-10 | 9.851e-10 | 1.202e-9 |
| Left stellar neighbourhood, Hamiltonian | Original Chombo | 8.460e-7 | 1.628e-6 | 2.281e-6 |
| Left stellar neighbourhood, Hamiltonian | Point values | 8.461e-7 | 5.359e-8 | 7.807e-9 |
| Left stellar neighbourhood, momentum | Original Chombo | 3.238e-7 | 7.587e-7 | 1.718e-6 |
| Left stellar neighbourhood, momentum | Point values | 3.236e-7 | 2.035e-8 | 3.594e-9 |

The transfer change restored decreasing RMS with refinement in the left
stellar neighbourhood. At `N1 = 256` the Hamiltonian and momentum RMS
there were about 292 and 478 times smaller, respectively. The
full-domain RMS was lower at all three resolutions in this comparison,
and its resolution sequence was still nonmonotone or increasing. This
isolated test establishes the improvement from the transfer change.

### Combined 4+1D and 5+1D configurations

The release runs combined Chombo_BX point transfers with the application's
resolution-dependent refinement coverage and Sommerfeld settings. Both
runs used `L = 512`, `N2 = N1/2` and fixed refinement hierarchies during
evolution. The 4+1D setup used six refined levels above the base grid and
sampled the Sommerfeld right-hand side at the nearest valid cell. The 5+1D
setup used two refined levels and sampled it at the third valid cell. These
application settings are part of the measured result. [Parameters and reproduction commands](https://github.com/boxuange/N-2-cartoon-bosonstar/blob/b3a0cea30a517521cb58edcd4efe0677cbc0b7fe/Examples/ScalarField_2D/convergence/README.md)

Across `t = 0, 2, 4, 6, 8`, Hamiltonian and momentum RMS decreased from
`N1 = 64` to `128` to `256` in both the full domain and the neighbourhood
of each star. The full-domain diagnostic weights the composite AMR grid
by proper volume. The stellar masks use coordinate radii of 6 for 4+1D
and 40 for 5+1D. The table shows `t = 8`, with the left stellar
neighbourhood as the local example. The right star showed the same
monotonic trend.

| Spacetime | Region | Constraint RMS | N1 = 64 | N1 = 128 | N1 = 256 |
| --- | --- | --- | ---: | ---: | ---: |
| 4+1D | Full domain | Hamiltonian | 8.039e-10 | 1.424e-10 | 3.303e-11 |
| 4+1D | Full domain | Momentum | 4.484e-10 | 3.394e-11 | 1.148e-11 |
| 4+1D | Left star | Hamiltonian | 8.461e-7 | 5.359e-8 | 7.729e-9 |
| 4+1D | Left star | Momentum | 3.236e-7 | 2.035e-8 | 3.379e-9 |
| 5+1D | Full domain | Hamiltonian | 4.432e-9 | 1.943e-10 | 1.347e-10 |
| 5+1D | Full domain | Momentum | 1.184e-9 | 7.614e-11 | 5.739e-11 |
| 5+1D | Left star | Hamiltonian | 4.395e-7 | 1.534e-8 | 1.362e-9 |
| 5+1D | Left star | Momentum | 1.173e-7 | 5.247e-9 | 5.761e-10 |

These are residual RMS comparisons for the listed short fixed-hierarchy
runs. A convergence-order measurement requires additional comparisons of
differences between resolutions in a common norm.

A fresh Linux source build produced all four required libraries. With
those libraries, the application reproduced the full-domain constraint
diagnostics in both dimensions at `N1 = 64` through `t = 2`.

## License and upstream documentation

The Chombo source and its upstream acknowledgements are retained under
the Chombo license. [Copyright and license](Copyright.txt) · [Chombo for GRChombo](https://github.com/GRTLCollaboration/Chombo)

<details>
<summary>Original Chombo README</summary>

# The Chombo readme

                       Chombo
           Applied Numerical Algorithms Group
    National Energy Research Scientific Computing Center
          Lawrence Berkeley National Laboratory
                 chombo@lbl.gov
              http://chombo.lbl.gov

## Disclaimer/Copyright

See "Copyright.txt" in this directory.

##  Welcome to the Chombo 3.2 development package.

This README file contains an extremely terse description
of the Chombo software distribution.  We describe

(1)  What Chombo is.
(2)  User feedback mechanisms.
(3)  Where to find further documentation.
(4)  Software requirements for Chombo installation.
(5)  Installation and porting procedures.
(6)  Examples.

More complete documentation is contained within the distribution,
either in the doc subdirectory of this directory, or in the doxygen
documentation which may be generated by running "make doxygen" in the
Chombo/lib directory, or online, at http://Chombo.lbl.gov.

## What is Chombo?

The Chombo package provides a set of tools for implementing finite
difference and finite-volume methods for the solution of partial
differential equations on block-structured adaptively refined
logically rectangular (i.e. Cartesian) grids. Both elliptic and
time-dependent modules are included.  Support for parallel platforms
and standardized self-describing file formats are included.

Chombo's design is uniquely flexible and accessible.  Any collaborators
will be able to develop parallel applications to solve the partial
differential equations in which they are interested with far shorter
development times than would be possible without the infrastructure.
Very careful design and documentation allows entry to the software at
many levels, enabling the use of Chombo to investigate deep
technical issues of adaptive mesh refinement algorithms or to simply
adapt the example applications to solve scientific problems of interest.

## Feedback and questions

User feedback should be directed to <chombo@lbl.gov>.
We are happy to field all questions and comments.

Also, there is a Chombo users e-mail list at
<chombousers@lbl.gov>, which has been an excellent resource for
sharing ideas and questions with other Chombo users, many of whom are
quite expert users of Chombo. (The Chombo developers do follow the
chombousers mailing list as well.)

## Documentation

The Chombo Design documents are included in the Chombo source
distribution in the Chombo/doc/ directory, and may also be found on
the Chombo website (http://Chombo.lbl.gov). These documents include
descriptions of both algorithms and the APIs of the Chombo
package. There are also detailed installation and requirements
descriptions.

If the doxygen utility is installed on your system, the Chombo html
reference manual may be generated by running "make doxygen" in the
Chombo/lib directory and will then installed at:

     Chombo/lib/doc/doxygen/html/index.html

The HTML files are produced directly from the source code using
the doxygen software, and document every class and function within the
public interface of the Chombo distribution. A link to the
doxygen-generated documentation may also be found online at the Chombo
website.

## Tested platforms and compilers.

GNU C++ (g++) 3.4 or higher -- stable releases only.

Intel C++ (icc/icpc) for Linux, Versions 10,11.

IBM C++ (xlC) version 5 and 6.  Recently tested on IBM SP2 with AIX 5.2.

SGI/MIPSpro C++ (CC) version 7.  Not recently tested in
serial on a IRIX64 platform.

Chombo has built at various times in the past (but not recently)
on compilers from: Compaq, KCC, Sun, Fujitsu.

Chombo has been compatible with all Fortran 77 compilers that
we have tried.  These include g77, gfortran, Intel ifc/ifort, IBM xlf*,
PGI pgf77/pgf90, Sun f77, DEC/Compaq f77/90/95, Cray T3E f90, Fujitsu f90.

Chombo works with all the MPI implementations we have tried.

We strive to make the Chombo code compliant with the ISO/IEC 14882 C++
Standard (1998).  Some C++ compilers are still not fully compliant
and may not be able to build Chombo.  In particular, building templates
is known to be a problem in some compilers (e.g. pgCC).

We would like to hear about successful builds with other compiler/platforms.
Please send email to <chombo@lbl.gov>.

## Installation

Installation is described in more detail in  doc/chomboDesign.pdf.
Chombo uses GNU make as its build engine.  Chombo can be built with
several options which are specified by setting make variables on the
command line if the defaults are not desirable.  The resulting library
names reflect the option values, so libraries with different sets of
options may be built and used without conflicting with each other.

The main options are: choice of C++ and Fortran compilers, number of
dimensions (1,2,3,4,5, or 6 ), floating point precision (float or
double), with optimization or debugging, serial or parallel, with or
without performance profiling, with HDF5 files or not, with memory
tracking or not, with 32 or 64bit pointers on systems that support
both.

Many packages address these options with a configure procedure. The
problem is that the options then tend to be mutually exclusive for the
installation.  Our approach requires some additional vigilance from the
installer (since configure is not going to auto-magically figure
everything out for you), but has the advantage of allowing multiple
versions (e.g. 2d and 3d, serial and MPI, etc) to be used
simultaneously.

## Prerequisites:

   1.
If you want to use the Chombo facilities for writing data files,
you will need the HDF5 package installed on your machine.  See:

   http://www.hdfgroup.org/HDF5

Chombo works with versions 1.4.1 through 1.8.x.  To run with HDF5 1.8 you
need to compile with the 1.6 compatibility flags.


We would suggest that HDF5 be installed with the configure options
"--enable-production".

   2.
If you are going to run Chombo in parallel, you will need a
functioning MPI-1.2 compliant C-binding and a parallel version of HDF5
built with that MPI.

Use the "--enable-parallel" configure option for HDF5.  Install the
parallel libraries into a separate directory from the serial libs.

Chombo should build with any standard-compliant implementation of MPI.

The Argonne Lab version of MPI, called MPICH, is freely available from:

    http://www.mpich.org

Chombo has been successfully built with MPICH and the IBM, SGI
and Cray implementations of MPI.

   3.
You will need the GNU version of make to build Chombo.
Any non-ancient version should work.

You can check to see if you have GNU make by running the command:

      make --version

If this doesn't say it is GNU make, try

      gmake --version

If this works, you should _always_ use 'gmake' on
Chombo code.  Nothing else needs to be changed.

If this doesn't say it is GNU make, you need help from a local expert
to find GNU make on your system or install it.  It can be downloaded
from:
    http://directory.fsf.org/wiki/Make


   4.
You will need perl to build Chombo.  Any version 5.x should work.
Available from:

    http://www.perl.org/get.html

## To build Chombo:

   0. Download and untar the source.  This will give you a directory
named "Chombo".

   1. Customizing for the local computer

Customizing the Chombo make system is done by setting make variables.  You
should not have to change any of the Chombo makefiles except one:
"Chombo/lib/mk/Make.defs.local".  The command 'make setup' will create this
file from a template that contains instructions for setting the make
variables that Chombo uses.  These variables specify what configuration to
build by default, what compiler and compiler options to use, where to find
the HDF library and include files, etc.

The Chombo makefiles already know how to set the compiler options for a
variety of compilers, so you may not need to customize these.  The default
values for the configuration variables are in the file:
"Chombo/lib/mk/Make.def.defaults", and you may wish to reset these to
different values in "Make.defs.local".  It is likely that you will have to
set the HDF variables, since they vary from system to system.

You can see some examples of setting the make variables in the file 
Chombo/lib/mk/local/Make.defs.ANAG,
which is what we use here on our local network.  This subdirectory also
contains several other files for specific supercomputers that we use
(eg. The NERSC computers "hopper" and "carver", the OLCF computer
"jaguar", etc.).  You can use these files by copying or symlinking
them to "Chombo/lib/mk/Make.defs.local".

If you must customize the makefile variables differently for multiple
computers that share the same copy of the Chombo files, you can do this
by creating a file in "Chombo/lib/mk/local" for each different computer.
The filename must be "Make.defs.<name>" where "<name>" is the same as
the output from the "uname -n" command (or the "hostname" command if uname
does not work).  The Chombo make system will load this file only when it
is running on the computer with that name.

Every time you modify "Make.defs.local", the main makefile in the "Chombo/lib"
directory will check the makefile variables to see that they have valid values.
A frequent mistake is to use invalid values for the HDF* variables, especially
the HDFMPI* variables.  If you do not have MPI installed, you should not set
the MPICXX and HDFMPI* variables.

Most of the major Chombo make variables can be set on the 'make' command
line, so once you learn which variables you want to change, it is easy
to build multiple configurations of the Chombo code without modifying the
makefiles.

More documentation for using the Chombo make system can be found in:
  1) the file Chombo/lib/mk/README
  2) the "Requirements" and "Installation" sections of
     "Chombo Software Package for AMR Applications Design Document"

   2.  Compiling the Chombo code into libraries and executables

Enter the Chombo/lib directory.  Type: "make all"

This will check the variables that are set in "Make.defs.local" and
complain if they are invalid.  This check will be run every time
"Make.defs.local" is changed.  If the variables are ok, it will build the
default version of the Chombo libraries and test programs.

The top level GNUMakefile has a description of the other targets.

When make completes, it will have built a set of archive libraries
in Chombo/lib/.  The library names are different for each version of
Chombo that you can build.  The pattern is:

  lib<libname><N>d.<OS>.<c++compiler>.<f77compiler><.DEBUG><.PROF><.MPI><.64>

where:
  <libname> corresponds to the subdirectories of Chombo/lib/src
  <N> is the value of the DIM variable, (the number of dimensions) (1,2,3,4,5,6)
  <OS> is the operating system name (computed automatically)
  <c++compiler> is the name of the C++ compiler, taken from the CXX variable.
  <f77compiler> is the name of the Fortran compiler, taken from the FC variable.
  <.DEBUG> is present if the DEBUG variable is TRUE and absent otherwise
  <.PROF> is present if the PROFILE variable is TRUE and absent otherwise
  <.MPI> is present if the MPI variable is TRUE and absent otherwise
  <.64> is present if the USE_64 variable is present and absent otherwise

Note: the compiler variables (CXX and FC) may include a path and
options, but only the command name is stored in the library filename.

The Chombo makefiles support parallel build using the GNU make '-j' option.
The libraries and test and example programs can be built in parallel but
must be built separately using the commands:
   make -j 6 all
   cd ../example ; make -j 6 example

The number of processes (6 above) should be set to whatever makes the
build go the quickest.  Using too many processes will slow things down.
The optimal value is usually around 2-3 times the number of physical
CPUs in the computer.

There are various kinds of errors that might occur in making Chombo.
Read the documentation for details of how to diagnose and correct
these errors.


   3.  Running the Chombo test programs

Type: "make run"

This will try to run all the Chombo tests.  Several results are possible.
1) none of the programs run
2) all of the programs run and complete successfully with no errors
3) one or more programs do not run or abort or run with errors

If 1) happens, it might be because there is a dynamic library
directory missing from the LD_LIBRARY_PATH environment variable.  This
is usually indicated by an error message that says something about being
unable to load (or find) a file (or library) named lib<something>.so
(possibly with numbers appended).

The HDF5 library is a likely culprit.  The path set in the HDFLIBFLAGS
and HDFMPILIBFLAGS make variables probably should be in the
LD_LIBRARY_PATH environment variable too.

The canonical output from a Chombo test program looks like:

   Running broadcastTest for configuration 2d.Linux.g++.g77 ...
      broadcastTest: passed all tests
   ... broadcastTest finished with status 0

If the status value is not 0, the test failed.  A failed test may print
other messages.  If many tests fail, there's probably something wrong
with the compiler options that were used.  Try changing the CXXFLAGS
and FFLAGS variables in Chombo/lib/mk/Make.defs.local.

If a test fails with a segmentation violation or a stack overflow, it
may mean you need to increase the stack size available to your
processes.  How to do this varies depending on the operating system
and shell, but the command is usually something like 'limit stacksize
25600' or 'ulimit -s 25600'.

To recompile Chombo after changing compiler options, you must first type
"make realclean" then "make all".  Alternatively, if you don't want to
destroy the existing copy of the libraries, you can use the XTRACONFIG
make variable to produce a set of Chombo libraries with different filenames.
For example:

      make all XTRACONFIG=.O3 CXXFLAGS=-O3 FFLAGS=-O3

will compile Chombo with -O3 and name all the library files with
the pattern: lib<name><config>.O3.a.

If you continue to get errors while building or testing, send email to
<chombo@lbl.gov> with the output from running the commands 'make vars'
and 'make all'.  If the problem happens while running the test programs,
also include the output from 'make run'.  Also include a copy of
Chombo/lib/mk/Make.defs.local.  It is also helpful to list the versions of
the compilers and operating system used.  (e.g., "g++ -dumpversion" and
"g77 -v" and "uname -a").




## Info for Porting Chombo

If you are endeavoring to make our code run in a new environment
you should know the following from Chombo:

1. Chombo neither throws nor catches any exceptions.  Exception handling
can safely be turned off. Chombo does makes use of STL, and most vendors
have implemented their STL with exceptions, hence most compilers will
complain about their own STL if you turn exceptions off.

2. Chombo is not currently MT-safe.  There are only a very small number
of routines that are known MT-unsafe, but the code has not been scrubbed.
This work will depend on demand.

3. HDF5 currently does not supply an MT-safe version, although the
next major release does make this promise.

</details>
