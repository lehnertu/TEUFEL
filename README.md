# TEUFEL
THz Emission from Undulators and Free-Electron Lasers
=======================================

This is a C++ project to support tracking of charged particles in
arbitrary external fields and to compute the electromagnetic radiation
emitted by these particles using the Liénard-Wiechert formula.
A mutual interaction with a co-propagating electromagnetic field
is described with a 1-dimensional description of the field using
a predefined mode of electromagnetic waves.

The particles are distributed over several compute nodes which communicate
using OpenMPI. In this computing model a Bunch() is an ensemble of particles
residing on a single compute node. The Beam() may contain a number of bunches
with different properties (like mass and charge of the particles).
The Beam() is distributed over all available compute nodes which
each track their own particles independently. 

Every particle stores its full trajectory data. All field computation is done
after the tracking is finished. Every compute node computes the fields of
its own particles which are then gatherd onto the root node for file output.
In addition to the MPI-parallelization, the field computation is
parallelized on the nodes using the OpenMP shared memory model.
This requires that the full field storage of a single observer
can be held in the node memory.

Functionality
-------------
- particle tracking using different pusher algorithms (Euler, Vay)<br>
  see \ref ChargedParticle
- evolution of co-propagating electromagnetic radiation
- radiation emission towards a single observation point or observation screen
- several external field objects (homogeneous dipole, planar undulator ...)
- the trackig problem is defined by a human-readable XML file
- a built-in calculator allows easy computation of input parameters within the input file

Running TEUFEL
--------------
TEUFEL provides two executables. `teufel_mpi` uses MPI to distribute particles
across processes and OpenMP for shared-memory parallelism on each node. `teufel`
is the single-process version: it uses OpenMP across threads on one node and
does not require MPI at runtime.

After the tracking every node computes the observed fields from its own set of particles.
This is the most time-consuming step of the computation. It is addidionally parallelized
using the shared-memory model Open-MP. This way all CPU's available on one node
can cooperate to compute the fields. Only a single copy of the fields (which can be very large)
needs to be held in memory. After every node has computed the fields from its own particles
the total fields are gethered onto the master node (using MPI) and written to file.

As an example, when running a problem on an 8-core workstation where the
fields (and necessary communication buffers) fit into the memory twice,
one would start TEUFEL with 2 nodes each using 4 CPU's

For a multi-node or multi-process run, launch `teufel_mpi` with MPI, for example:

```sh
mpirun -n 2 --cpus-per-rank 4 --oversubscribe ./build/teufel_mpi input.xml
```

For a single-node run using OpenMP only, run:

```sh
OMP_NUM_THREADS=8 ./build/teufel input.xml
```

On a cluster one would have to submit a batch job with te according information.

Build and Installation
----------------------

TEUFEL uses CMake and automatically fetches pinned versions of pugixml, muParser, and Eigen during the first configure. pugixml and muParser are built as static libraries in the build directory; Eigen is header-only. SDDS is linked from the static archives bundled in `lib/SDDS`.

The build still requires a C++17-capable compiler, Git, CMake 3.24 or newer, and development packages for HDF5, zlib, MPI, and OpenMP. These system libraries are intentionally not bundled: MPI and OpenMP must match the compiler/toolchain used to build TEUFEL. On Debian/Ubuntu, the prerequisites can be installed with:

```sh
sudo apt install build-essential cmake git libhdf5-dev zlib1g-dev libopenmpi-dev openmpi-bin
```

On systems where prerequisites are already provided (for example, on a cluster), load the matching compiler, MPI, and HDF5 modules before configuring. CMake discovers HDF5, zlib, MPI, and OpenMP from the active system/toolchain.

Build from a fresh checkout:

```sh
git clone https://github.com/lehnertu/teufel.git
cd teufel
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

The first configure requires internet access to clone the pinned dependency revisions. Set `-DBUILD_TESTS=OFF` to skip TEUFEL test executables.

Install both executables to a chosen prefix with `cmake --install build --prefix <prefix>`. They statically include pugixml, muParser, and the bundled SDDS archives. Eigen is header-only. Both executables use the platform's HDF5, zlib, OpenMP, and C/C++ runtime libraries; `teufel_mpi` additionally requires a compatible MPI implementation. These are not fully self-contained binaries.

Documentation
-------------

We aim at fully documenting the code for easy reuse and maintenance.
If Doxygen is installed, build the API documentation with:

```sh
cmake --build build --target doc
```

Open `doc/html/index.html` in a browser to view it. Set `-DBUILD_DOCUMENTATION=OFF`
when configuring to omit the optional documentation target.

The in-progress user manual can be built as a PDF if `latexmk` or `pdflatex`
and the LaTeX packages used by the document are installed:

```sh
cmake --build build --target manual
```

The PDF is generated in `build/doc/UserManual.pdf` and automatically copied to
`doc/UserManual.pdf`. Set `-DBUILD_MANUAL=OFF` when configuring to omit the
optional manual target.
 
Testcases
---------

A number of test cases is provided which serve both for code benchmarking
against known results and as coding examples. All tests are built by default
in the build directory. For running all the checks in sequence,
right away from the build directory, a script is provided in the main folder:

<pre>
./run_tests
</pre>

- teufel.integrate_field.cpp : Test case for handling of Bunch::integrateFieldTrace()
- teufel.bunch.cpp : test case for handling of particle bunches
- teufel.magnet.cpp : circular trajectory of an electron in a homogeneous dipole magnet
- teufel.undulator.cpp : Undulator test case
- teufel.loop.cpp : field generated by an electron in circular motion at the center of the trajectory
- teufel.EcrossB.cpp : straight trajectory in crossed electric and magnetic fields
- teufel.electrostatic.cpp : Electrostatic test case
- teufel.RadPush.cpp : Radiation push of a free electron
- teufel.DiffractionScreen.cpp : fields of a free electron recorded on an annular diffraction screen
- examples/undulator_matching.xml
- examples/elbe-u300.xml

To check for memory leaks the tool [Valgrind](http://valgrind.org) is recommended.

<pre>valgrind --tool=memcheck tests/teufel.xxx</pre>

>>>>>>> development branch for 1D FEL interaction
For some testcases and examples python scripts for visualizing the data are
provided in the scrips/ directory. For reading HDF5 files these scripts use the
[h5py](http://www.h5py.org/) library which can be installed from the "python-h5py" package on most Linux systems.

Code quality
------------
To check for memory leaks we use the tool [Valgrind](http://valgrind.org).

<pre>
valgrind --tool=memcheck build/teufel.xxx
</pre>

We try to eliminate all warnings that a systax checker may give:

<pre>
cppcheck --enable=warning src
</pre>


Known Issues
------------
- OpenMPI leaks memory (nothing we can do about it)
- parseBeam leaks memory
- masterBeam->WriteWatchPointHDF5 leaks memory

A list of open issues in the code can be found after building the documentation under
Related Pages -> Todo list

