.. _manual-sec-development:

Developing Galacticus
=====================

The Galacticus Build System
---------------------------

Galacticus uses a GNU Make-based build system. Dependencies are automatically discovered, and extensive meta-programming and preprocessing of source files is undertaken as part of the build. As a result, the build system is complicated. This section describes it in detail: the Makefile and its configuration knobs, the incremental-build machinery, the special comment markers that the build scripts read from source files, the automatic-discovery and code-generation steps, and the files everything produces.

A build proceeds, conceptually, in four phases:

#. **Cataloging**: the source tree is scanned for directives, module declarations, ``use`` statements, ``include`` statements, and ``program`` units, producing the generated makefiles and XML catalogs under ``$(BUILDPATH)`` that drive the rest of the build (see :galacticus-ref:`buildDiscovery`).
#. **Preprocessing**: each Fortran source file is run through the source-tree preprocessor (see Section :galacticus-ref:`sourceTreePreprocessor`), which expands directives into generated code, producing ``*.p.F90`` files.
#. **Compilation**: preprocessed sources are compiled, with compiler diagnostics remapped back to original source line numbers.
#. **Linking**: for each executable, the set of required objects is read from its ``.d`` file, input-parameter and source-digest metadata objects are generated and compiled, and everything is linked with the required external libraries in the correct order.

The Makefile
~~~~~~~~~~~~

Build options
^^^^^^^^^^^^^

Each of the following make variables (settable on the command line or from the environment) controls a single aspect of the build, and they may be combined freely:

``MPI``
   ``no`` (default) or ``yes``: an MPI-enabled build. ``-DUSEMPI`` is defined, and the compilers default to ``mpif90``/``mpicc``/``mpic++`` (overridable via ``MPIFCCOMPILER`` etc.).

``LIBRARY``
   ``no`` (default) or ``yes``: a shared-library build of ``libgalacticus.so``. Adds ``-fPIC`` and heap trampolines, and activates the library-interface generators (see Section :galacticus-ref:`buildLibraryInterface`).

``PROFILER``
   ``none`` (default), ``gprof``, or ``perf``: instrument the code for a profiler, with ``-pg`` for ``gprof``, or frame pointers (``-fno-omit-frame-pointer``) for ``perf``.

``ODEPROFILE``
   ``no`` (default) or ``yes``: profile the ODE solver (``-DPROFILE``).

``DEBUGGING``
   ``no`` (default) or ``yes``: a debugging build. ``-DDEBUGGING`` is added to ``GALACTICUS_FCFLAGS`` (and exported), as the build's code generators and dependency scanner read it from there.

``BUILDPROFILE``
   ``no`` (default) or ``yes``: profile the build itself. Every recipe is run through the ``profiler.sh`` wrapper SHELL to collect timing and memory data (see Section :galacticus-ref:`buildProfiling`). This does not change the code built.

``PGO``
   ``no`` (default), ``generate``, or ``use``: the two phases of a profile-guided optimization build, which made the executable 6--13% faster, depending on the model, in tests on one machine (see issue #1449). The profiles that the second phase uses are located by object file path, so both phases use the same build directory (``work/buildPGO/`` on its own):

   #. ``make PGO=generate Galacticus.exe`` builds an instrumented executable, ``Galacticus.exe_PGOInstrumented``, which runs several times slower than a normal build. Each run of it adds execution counts to ``*.gcda`` profile files in the build directory. Run it, from the repository root, on the training models in ``testSuite/parameters/pgo/``. Counters are updated atomically, so training runs may use several OpenMP threads.
   #. ``make PGO=use Galacticus.exe`` rebuilds using those profiles, producing ``Galacticus.exe_PGO``. It stops with an error if there are no profiles.

   Profiles are valid only for the exact source and flags they were generated from, so rebuild and retrain after any change. Switching phase rebuilds everything (see the build configuration stamp, below); any change in the configuration of a ``generate`` build deletes existing profiles; and a ``use`` build is redone if any profile has changed since it was last built. Code that training did not reach is optimized as in a normal build (``-fprofile-partial-training``). The ``PGO Build`` workflow (``.github/workflows/pgo.yml``) runs both phases weekly, and for each version tag, and publishes the result as the release asset ``Galacticus.exe_PGO``. The profile changes compiler optimization decisions, so results of baryonic models can differ from those of a normal build: differences begin at the level of floating-point round-off, but the ODE solver can amplify them in individual galaxies.

Files generated during the build (with the exception of final executables) are written to the directory specified by the ``BUILDPATH`` variable. Each of the above options that changes the code built adds a tag to both this directory and the suffix (``SUFFIX``) given to executables, so that each combination of options is built separately, and the results can coexist: the tags are ``MPI``, ``Lib``, ``Debug``, ``ODEProf``, ``GProf``, ``Perf``, and ``PGO``, in that order (except that the instrumented executable of ``PGO=generate`` has the suffix ``PGOInstrumented``). For example, ``make MPI=yes PROFILER=perf Galacticus.exe`` builds in ``work/buildMPIPerf/`` and produces ``Galacticus.exe_MPIPerf``. With none of these options, ``BUILDPATH`` is ``work/build/`` and the suffix is empty. Setting ``BUILDPATH`` or ``SUFFIX`` explicitly overrides the derived value - for example, ``make MPI=yes SUFFIX= Galacticus.exe`` produces plain ``Galacticus.exe``.

Every preprocessed source and object also depends on a build configuration stamp, ``$(BUILDPATH)/buildConfiguration.stamp``, which records the compilers and all compiler flags. The Makefile rewrites it, once it has been read in full, only when they change, so that any change in configuration not reflected in the build directory - such as ``LTO``, ``GALACTICUS_FCFLAGS``, or a newly detected library - rebuilds everything, rather than linking objects built under the old configuration with those built under the new. Invocations that run only utility targets (``clean``, ``tidy``, and the ``parameters-*`` targets) leave it unchanged.

``GALACTICUS_BUILD_OPTION`` (deprecated)
   The former way to select a build configuration, which allowed only one of a fixed set: ``default``, ``MPI``, ``lib``, ``gprof``, ``perf``, ``odeprof``, or ``compileprof``. It is still accepted, with a warning, and is mapped onto the options above. It keeps its original executable suffixes (none for ``MPI``; ``_lib``, ``_gprof``, ``_perf``, and ``_odeProf`` for the others) so that existing command lines produce the same files.

.. _manual-sec-buildKnobs:

Configuration knobs
^^^^^^^^^^^^^^^^^^^

The following make variables (settable on the command line or from the environment) control the build:

``FCCOMPILER``, ``CCOMPILER``, ``CPPCOMPILER``
   The Fortran, C, and C++ compilers (defaults: ``gfortran``, ``gcc``, ``g++``; MPI builds default to the MPI wrappers, overridable via ``MPIFCCOMPILER`` etc.).

``GALACTICUS_FCFLAGS``, ``GALACTICUS_CFLAGS``, ``GALACTICUS_CPPFLAGS``, ``GALACTICUS_F77FLAGS``
   Extra per-language flags appended to the built-in flag sets — typically ``-I``/``-L`` paths for locally-installed dependencies. Note that the availability probes for ANN, qhull, and libmatheval compile against *only* ``GALACTICUS_CPPFLAGS`` (see :galacticus-ref:`buildConfigProbes`).

``LTO``
   ``enabled`` (default) or ``disabled``. Link-time optimization uses ``-flto=jobserver`` so that the parallelism of the link-time recompilation is governed by make's job server rather than the machine's CPU count; disable on platforms where LTO causes problems (e.g. ``dsymutil`` memory exhaustion on Apple Silicon).

``CONSOLIDATE_USES``
   ``yes`` (default) or ``no``. Whether ``USE`` statements are consolidated before compilation. Galacticus code places ``USE`` statements in each procedure, but gfortran reads a module, and creates new copies of every symbol that the names imported reach, for every ``USE`` statement (`GCC PR 117474 <https://gcc.gnu.org/bugzilla/show_bug.cgi?id=117474>`_). For a class module, those symbols are the closure of every type and type-bound procedure reachable from it, so a single ``USE`` can cost hundreds of megabytes; the copies persist until the whole file is compiled, and the time taken to build the file's derived types grows as the square of their number. Before each preprocessed source is compiled, ``scripts/build/consolidateUses.py`` therefore moves ``USE`` statements from its procedures to its specification part (or removes them, where the module's specification part, or a submodule's parent, already provides the same entity), writing the result to ``*.pc.F90``, which is compiled in place of ``*.p.F90``. This reduced the time to compile the largest files by factors of up to 20, and their peak memory from 9--15 GB to under 1 GB. It also shrinks the module files that modules write.

   A name is moved only where that cannot change what any name means: each procedure (or the specification part) which mentions the name must itself import the same entity, or be contained in a procedure which does. Imports which are conditional (inside a preprocessor conditional, or behind an OpenMP ``!$`` sentinel), in interface bodies, or from ``USE`` statements without an ``ONLY`` list are never moved, nor are ``assignment(=)`` and intrinsic operators, whose visibility can change the meaning of a statement which does not name them. Moved names are declared ``PRIVATE`` in a module whose default accessibility is public, so its interface is unchanged. Line numbers are preserved (moved statements are joined to the ``module`` or ``submodule`` statement with ``;``), so compiler diagnostics are mapped back to the original source as before. Any file whose structure the script does not understand is compiled unchanged. Set ``CONSOLIDATE_USES=no`` to compile the preprocessed sources as they are, for example to check that a problem is not caused by consolidation.

``LOCKMD5``
   ``yes`` (default) or ``no``. Whether the source-digest computation takes ``flock`` locks on its per-file ``.md5`` sidecar caches. Locks are only actually used under parallel make (``-j``); they serialize concurrent builds sharing a build directory (e.g. several executables linking at once, each running ``sourceDigests.py``). The Makefile forces ``no`` when only a single target was named on the command line.

``OFDLOCKS``
   ``enabled`` (default) or ``disabled``: whether to use open-file-description locks (``-DOFDLOCKS`` vs. ``-DNOOFDLOCKS``) for run-time file locking.

``USEGIT2``
   Set to ``no`` to force the build to *not* use ``libgit2`` (falling back to the ``git`` command line) even when it is available. Static builds force this automatically.

``GALACTICUS_OBJECTS_DEBUG``
   Set to ``yes`` to define ``-DOBJECTDEBUG``, enabling object life-cycle debugging output.

``SUFFIX``
   Appended to executable names (set automatically by the profiling build options, e.g. ``Galacticus.exe_gprof``).

``PREPROCESSOR``
   Name of the C preprocessor, recorded in the build metadata (the ``.p.Inc``\ →\ ``.inc`` rule currently invokes ``cpp`` directly).

.. _manual-sec-buildConfigProbes:

Feature-availability probes
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Optional dependencies are detected by compile probes whose results are written to ``$(BUILDPATH)/Makefile_Config_<Name>`` fragments (included into the Makefile) that append ``-D<SYMBOL>AVAIL`` or ``-D<SYMBOL>UNAVAIL`` to the relevant flags variables. The identically-shaped probes (OFD file locking, FFTW3, ANN, qhull, libmatheval) share the ``CONFIG_PROBE`` canned recipe in the Makefile — adding a new probe is a ``-include`` line, a rule, and one ``$(call CONFIG_PROBE,...)``. The Proc probe (which must also *run* its compiled binary) and the libgit2 probe (which has static-build and opt-out variants) are hand-written.

Two caveats a maintainer should know:

* The C/C++ probes for ANN, qhull, and libmatheval compile against only ``GALACTICUS_CPPFLAGS``, *not* the full ``CPPFLAGS``. The latter adds ``-I$(BUILDPATH)/``, which can contain zero-byte header stubs left by an earlier unavailable-result build (created by the Makefile's generic ``%.h`` rule for headers that were preprocessed out). Such a stub satisfies the probe's ``#include`` and flips the probe to a spurious *available* result on a machine without the real headers — after which the real compile fails. The libgit2 probe hit this trap first and carries the original explanation.
* Probe results are cached in the ``Makefile_Config_*`` fragments and only regenerated when the probe *source* changes — not when the machine's installed libraries change. After installing or removing an optional dependency, delete the corresponding ``$(BUILDPATH)/Makefile_Config_*`` file (or the whole build directory) to re-probe.

Executable linking
^^^^^^^^^^^^^^^^^^

There is no generic ``%.exe`` pattern rule: ``findExecutables.py`` discovers every program in the source tree and writes an explicit rule for each into ``$(BUILDPATH)/Makefile_All_Execs``. Those generated rules contain only a dependency line and a ``$(call LINK_EXECUTABLE,...)``; the link procedure itself lives in two canned recipes in the main Makefile, so it has a single owner:

``LINK_METADATA``
   Enumerates every input parameter the target can accept (``parameterDependencies.py``, compiled into ``<stem>.parameters.o``) and computes per-type source digests (``sourceDigests.py``, compiled into ``<stem>.md5s.o``). Shared by executables and ``libgalacticus.so``.

``LINK_EXECUTABLE``
   ``LINK_METADATA`` plus the link step, which reads the object list from the target's ``.d`` file, appends the library flags computed by ``libraryDependencies.py``, and captures the linker's exit status so that a failed link fails the recipe (see :galacticus-ref:`buildStatusPropagation`).

.. _manual-sec-buildIncremental:

Incremental-Build Machinery
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Because so much of the build is generated, naive use of file timestamps would cause huge rebuild cascades: regenerating a file whose content did not change would still advance its mtime and invalidate everything downstream. The build system uses three cooperating mechanisms to keep incremental builds minimal. All three follow the same principle — *a generated file's mtime advances only when its content actually changes* — so understanding them is essential before modifying any generator.

.. _manual-sec-buildUpdateFiles:

Update-sentinel (".up") files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a generated file ``X`` whose generator should re-run when its inputs change, but whose *consumers* should re-run only when ``X``'s content changes, the build uses a sentinel pair::

   $(BUILDPATH)/X.up : <inputs>
           <generator writes X only-if-changed, then touches X.up>
   $(BUILDPATH)/X : $(BUILDPATH)/X.up
           @true

Make compares the *inputs* against the sentinel ``X.up`` (touched on every generator run), while downstream targets compare against ``X`` itself (mtime preserved when content is unchanged). The only-if-changed write plus sentinel touch is implemented by ``Galacticus.Build.FileChanges.update(..., prove_update=True)``: the generator writes to a temporary file, which either replaces ``X`` (if different) or is discarded (if identical). This pattern is used for preprocessed sources (``*.p.F90``), generated include files (``*.Inc``), and the OpenMP critical-section catalog, among others.

.. _manual-sec-buildBlobCaches:

Per-file cache blobs
^^^^^^^^^^^^^^^^^^^^

The cataloging scripts each keep a pickle cache ("blob") under ``$(BUILDPATH)`` recording per-source-file scan results, so a re-run rescans only changed files. The shared protocol (implemented in ``Galacticus.Build.ScanCache`` and documented in its docstring) is:

* Each file's entry is keyed by a canonical identifier of its path, and records the list of files whose content contributed to the entry (the file itself plus any followed includes or directive-referenced files).
* The blob's own mtime is the freshness reference: any tracked file with mtime newer than the blob forces a rescan of that entry. Adding or removing source files forces a full rescan.
* A missing, corrupt, or wrong-format blob silently degrades to a full rescan — cache problems can never fail the build. Scripts whose recorded entry structure changes bump an embedded version stamp so old-format caches are discarded.
* Blobs are themselves rewritten only-if-changed (preserving the blob mtime when nothing changed), which keeps the freshness window identical to a serial run. ``codeDirectivesParse.py``'s worker results are canonicalized before pickling for exactly this reason — so a parallel scan pickles byte-identically to a serial one.

Module-file update avoidance
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Compiling a Fortran source regenerates the ``.mod`` files of every module it defines, which would invalidate every user of those modules even when the module *interfaces* did not change. The ``%.o`` rule therefore compiles with ``-J$(BUILDPATH)/moduleBuild/`` (a staging directory) and then, for each module listed in the source's ``.m`` file, compares the staged ``.mod`` against the current one — moving it into place only if it differs. The generated ``<module>.mod: <object>`` rules in ``Makefile_Module_Dependencies`` likewise rebuild the owning object only when the ``.mod`` file is actually missing. Together these stop recompilation cascades through the module graph.

The directive-catalog stamp
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The three directive-catalog scripts (``codeDirectivesParse.py``, ``stateStorables.py``, ``deepCopyActions.py``) run in a single recipe, in that order, because the latter two read the ``directiveLocations.xml`` written by the first. Their outputs (``Makefile_Directives``, ``directiveLocations.xml``, ``stateStorables.xml``, and ``deepCopyActions.xml``) are all products of that one recipe: a stamp file, ``$(BUILDPATH)/directiveCatalogs.stamp``, records when the scripts last ran, and each output that other rules name as a prerequisite has an empty-recipe rule on the stamp. Since the scripts write their outputs only-if-changed, downstream targets rebuild only when catalog *content* changes, while the stamp's mtime stops the scripts re-running when nothing is out of date.

.. _manual-sec-buildMarkers:

Source-Code Markers
~~~~~~~~~~~~~~~~~~~

The build scripts key on a number of special comment markers in the source. None of these affect compilation directly — they exist purely for the build system — and a maintainer grepping for "why does this file depend on that?" usually ends up at one of these:

``!![`` … ``!!]``
   Delimits an embedded XML directive block (a *code directive* — see :galacticus-ref:`buildDiscoveryDirectives`). Parsed by ``Galacticus.Build.Directives`` and by the source-tree preprocessor; skipped by the plain-text scanners.

``!!{RST`` … ``!!}``
   Delimits an embedded documentation block, written in reStructuredText. Skipped by every scanner (prose inside could otherwise look like code, e.g. a ``program`` statement).

``!/ exclude``
   In a file containing a ``program`` unit: build the executable, but exclude it from the ``all`` target (``findExecutables.py``).

``!; <library>``
   The containing object requires linking against ``<library>``. Recorded in the object's ``.fl`` file and consumed by ``libraryDependencies.py`` at link time (``useDependencies.py``).

``!: <path> …`` (Fortran) / ``//: <path> …`` (C/C++)
   Explicit object-file dependencies: the named objects (usually ``$(BUILDPATH)``-relative ``.o`` paths) are added to the containing object's dependencies — used where a dependency exists through ``bind(c)`` interfaces or other channels invisible to the ``use``-statement scan (``useDependencies.py``).

``! NO_USES``
   Appended to an ``include`` statement of a *generated* include file: opts that include out of the automatically-generated dependency chain that orders ``Makefile_Use_Dependencies`` after include generation (``includeDependencies.py``). Used for includes (such as build-metadata files) whose content must not retrigger dependency analysis.

``!$GLC …``
   Directives consumed by ``postprocess.py`` to suppress spurious compiler warnings: ``!$GLC function attributes unused ::`` (unused module procedures), ``!$GLC attributes unused ::`` (unused variables, per enclosing unit), ``!$GLC attributes initialized ::``, ``!$GLC attributes interoperable ::``, ``!$GLC ignore outlive ::``, and ``!$GLC ignore unused ::``.

``!-->``
   Instrumentation lines written by the source-introspection machinery (including the ``.lmap`` line maps); ignored by directive extraction.

Two ordinary Fortran constructs also carry hard-wired dependency implications in ``useDependencies.py``: a named ``!$omp critical(<name>)`` section implies a dependency on ``openmp_utilities_data.mod`` (the section enumeration — see :galacticus-ref:`buildOpenMPCritical`), a ``!$omp parallel`` construct implies ``events_filters.mod``, and a ``program`` unit implies ``iso_varying_string.mod``.

.. _manual-sec-buildDiscovery:

Automatic Discovery
~~~~~~~~~~~~~~~~~~~

Interdependencies between source files, together with requirements for auto-generated code, are automatically discovered during the build process by processing of source files. All such automatic discovery is described below. The scanning scripts share several conventions: they parallelize their per-file scans through ``Galacticus.Build.ParallelScan`` (a fork-based pool that preserves result order, so outputs are byte-identical to a serial run, and reads make's ``-j`` setting from ``MAKEFLAGS``); they cache per-file results in blobs (see :galacticus-ref:`buildBlobCaches`); and they emit their generated makefiles and catalogs only-if-changed.

.. _manual-sec-buildDiscoveryDirectives:

Code Directive Parsing
^^^^^^^^^^^^^^^^^^^^^^

The modular nature of Galacticus is enabled through the use of directives embedded within the source code (XML documents inside ``!![`` … ``!!]`` comment blocks) which instruct the build system how to link together the various functions. Parsing of these directives is handled by the ``codeDirectivesParse.py`` script.

The script also writes ``$(BUILDPATH)/Makefile_Directives``, which carries the extra build dependencies implied by certain directives: for each ``functionClass`` and for the ``componentBuilder`` directive it makes the preprocessed source depend on the other files that feed it (e.g. ``_class.p.F90`` depends on every ``<component>`` directive file and on the component generator's Python sources), and it orders ``Makefile_Use_Dependencies`` and ``Makefile_Component_Includes`` after the preprocessed ``_class`` file.

The script also outputs ``$(BUILDPATH)/directiveLocations.xml``, which lists the files containing each directive. This is used by the other cataloging scripts to permit rapid processing of files associated with each directive.

State storables and deep-copy actions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Two further catalogs are generated in the same recipe (see the directive-catalog stamp above), and are read by the source-tree preprocessor when generating state-store and deep-copy code — which is why every preprocessing rule lists them as prerequisites:

* ``stateStorables.xml`` (from ``stateStorables.py``): every ``functionClass``, its concrete implementations, ``stateStorable`` types, and static event hooks.
* ``deepCopyActions.xml`` (from ``deepCopyActions.py``): every derived type participating in a ``deepCopyActions`` directive, expanded over each type's inheritance chain.

.. _manual-sec-buildOpenMPCritical:

OpenMP critical sections
^^^^^^^^^^^^^^^^^^^^^^^^

``enumerateOpenMPCriticalSections.py`` scans every Fortran source for named ``!$omp critical(<name>)`` sections and assigns each name an ID (in sorted-name order — a determinism contract the instrumented code relies on), writing ``$(BUILDPATH)/openMPCriticalSections.xml`` plus the ``openMPCriticalSections.count.inc`` and ``openMPCriticalSections.enumerate.inc`` include fragments used by the OpenMP wait-time instrumentation. The rule depends on all Fortran sources through an ``.up`` sentinel, so adding, removing, or renaming a critical section regenerates the enumeration, while a no-op regeneration does not cascade into re-preprocessing (the ``%.p.F90.up`` rules depend on the ``.xml``).

.. _manual-sec-buildExecutables:

Executable Files
^^^^^^^^^^^^^^^^

Files which produce executables (including the ``Galacticus.exe`` executable) are discovered by the ``scripts/build/findExecutables.py`` script: all Fortran files in the ``source`` directory (excluding vendored code under ``source/external/``) are parsed, and executable files are identified as those containing a ``program`` statement. For each, a rule invoking the Makefile's ``LINK_EXECUTABLE`` canned recipe is written to ``$(BUILDPATH)/Makefile_All_Execs``, and the executable is added to the ``all`` target unless the file carries a ``!/ exclude`` marker. Build artifacts mirror the hierarchical source tree (e.g. ``$(BUILDPATH)/tests/nodes.o``) while executables keep the historical flat, dot-separated names (``tests.nodes.exe``) so existing invocations keep working.

.. _manual-sec-buildModulesProvided:

Modules Provided
^^^^^^^^^^^^^^^^

Determination of which files provide which Fortran modules is carried out by the ``scripts/build/moduleDependencies.py`` script, which generates rules describing these dependencies (and how to build the module file by compiling the corresponding source file) and writes them to ``$(BUILDPATH)/Makefile_Module_Dependencies``.

Additionally, rules are generated which describe how to build the following classes of file:

``*.mod.d``
   Contains a list of all object files upon which the module depends. Used in constructing the final set of objects which must be linked to build an executable.

``*.mod.gv``
   Contains a list of all source files upon which the module depends. Used in constructing :term:`GraphViz` visualizations of dependencies.

``*.m``
   Contains a list of all modules provided by the corresponding object file. Used when building object files to test whether corresponding module files have been changed — allows avoidance of recompilation cascades if modules do not need to be updated (see :galacticus-ref:`buildIncremental`).

functionClass submodules
""""""""""""""""""""""""

Each concrete implementation of a ``functionClass`` is built *on the fly* as a Fortran submodule of the module hosting the class. ``moduleDependencies.py`` discovers these by walking each implementation file listed in ``directiveLocations.xml`` for the class's directive, synthesizing one submodule record per derived type (named ``<implementation>_``, with parent submodules following the type's ``extends`` chain). The generated rules encode two special behaviors: an implementation's preprocessed source (``<impl>_.p.F90``) is produced *as a side effect of preprocessing the functionClass base file*, so the rules gate each implementation behind its base (and force-regenerate the base if an implementation's file is missing); and ``<module>@<submodule>.smod`` targets tie submodule files to their owning objects.

.. _manual-sec-buildModulesUsed:

Modules Used
^^^^^^^^^^^^

Determination of which files use which Fortran modules is carried out by the ``scripts/build/useDependencies.py`` script, which generates rules describing these dependencies and writes them to ``$(BUILDPATH)/Makefile_Use_Dependencies``. Beyond literal ``use`` statements, the scan accounts for the implicit dependencies implied by directives (functionClass method modules, event hooks, global functions, enumerations, …) and by the source markers described in :galacticus-ref:`buildMarkers`.

Additionally, rules are generated which describe how to build the following classes of file:

``*.d``
   Contains a list of all object files upon which each object file depends. Used in constructing the final set of objects which must be linked to build an executable.

``*.gv``
   Contains a list of all source files upon which each file depends by virtue of ``use`` statements. Used in constructing :term:`GraphViz` visualizations of dependencies.

``*.fl``
   Contains a list of external libraries (one name per line) upon which each object file depends — populated from the module-to-library and include-to-library tables in ``Galacticus.Build.Libraries`` plus explicit ``!; <library>`` markers. Consumed by ``libraryDependencies.py`` to determine the final link line.

Conditional compilation
"""""""""""""""""""""""

The scanner honors preprocessor conditionals so that, for example, MPI-only ``use`` statements do not create dependencies in non-MPI builds. The set of defined macros is assembled from ``-D`` flags on active ``FCFLAGS`` lines of the Makefile and the ``Makefile_Config_*`` fragments (approximating ``ifdef``/``ifndef`` against the environment), from ``GALACTICUS_FCFLAGS``, and from the C compiler's predefined macros. Conditions that cannot be evaluated — ``ifeq``/``ifneq`` over make variables on the Makefile side, and ``#if <expression>`` or ``#elif`` chains on the source side — are treated as *active in every branch*: the scan deliberately over-approximates, since an unnecessary dependency merely costs a rebuild while a missed one silently produces stale builds. This behavior is pinned by the tests in ``scripts/build/tests/test_use_dependencies_conditionals.py``.

.. _manual-sec-buildIncludeDeps:

Included Files
^^^^^^^^^^^^^^

Dependencies on files due to the use of "``include``" statements (in both Fortran and C source files) are discovered by the ``scripts/build/includeDependencies.py`` script, which generates rules describing these dependencies and writes them to ``$(BUILDPATH)/Makefile_Include_Dependencies``.

All Fortran and C/C++ source files in the ``source`` directory are parsed. Files specified in any include statement in a source file are added as a dependency of that source file unless the source file is C/C++ and the named include file can be found in either ``source/``, a standard system include path, or in any include path specified in the ``GALACTICUS_CFLAGS`` or ``GALACTICUS_CPPFLAGS`` environment variables. This script also emits the ordering rule that makes ``Makefile_Use_Dependencies`` depend on every generated include file — the linchpin that guarantees generated includes exist before the use-scan reads them (opt out per include with ``! NO_USES``).

.. _manual-sec-parameterDependencies:

Parameter Dependencies
^^^^^^^^^^^^^^^^^^^^^^

All runtime parameters upon which a given executable may depend are discovered by the ``scripts/build/parameterDependencies.py`` script, which runs at link time (from ``LINK_METADATA``). It reads the target's ``.d`` file to find the participating objects, scans each corresponding source (preferring the preprocessed ``.p.F90``, and including the per-functionClass ``<stem>.p`` parameter listings dropped by the preprocessor) for ``inputParameter`` and ``objectBuilder`` directives, and writes ``$(BUILDPATH)/<stem>.parameters.F90`` — a ``knownParameterNames`` subroutine enumerating the de-duplicated, sorted parameter names, which the executable uses to detect unrecognized input parameters. Per-file results are cached in ``<stem>.blob``, and entries for files that leave the target are pruned.

.. _manual-sec-buildSourceDigests:

Source Digests
^^^^^^^^^^^^^^

To allow saved run states to be validated against the code that produced them, every ``functionClass``/``sourceDigest`` type participating in an executable carries an MD5 digest of its source. ``scripts/build/sourceDigests.py`` runs at link time (from ``LINK_METADATA``): for each type it hashes the defining source file plus every file it ``include``\ s (skipping non-deterministic inputs such as the build-environment and version includes), then composes each type's digest with those of its declared dependencies and inheritance chain, and emits ``$(BUILDPATH)/<stem>.md5s.c`` containing one ``char <type>MD5[]`` definition per type. Per-file digests are cached both in ``<stem>.md5.blob`` and in per-source ``.md5``/``.md5c`` sidecar files under ``$(BUILDPATH)``; sidecar access is serialized with ``flock`` locks when ``LOCKMD5`` is active (see :galacticus-ref:`buildKnobs`).

Code Generation
~~~~~~~~~~~~~~~

During build, code is generated automatically. Much of this is to link together functions within Galacticus (thereby permitting the modular nature of Galacticus), but also includes generation of various utility functions. All code generation is described below.

.. _manual-sec-codeBuildIncludeDirectives:

The node-component class hierarchy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``nodeComponent`` class hierarchy is generated from the ``<component>`` directives spread across ``source/objects/nodes/components/`` by the ``componentBuilder`` source-tree process hook (``python/Galacticus/Build/SourceTree/Process/ComponentBuilder.py``). A single ``<componentBuilder/>`` directive in ``source/objects/nodes/_class.F90`` triggers the hook while that file is preprocessed (see Section :galacticus-ref:`sourceTreePreprocessor`): it gathers, validates, and parses every ``<component>`` directive through the generator package ``python/Galacticus/Build/Components``, runs the generator's phased pipeline to synthesize the Fortran source, processes that fragment through the full preprocessor pipeline (expanding any directives the generator embedded in its own output), and grafts the result in place of the directive. The generated code therefore lands directly in ``$(BUILDPATH)/objects/nodes/_class.p.F90`` rather than in a separately-generated include file.

.. _manual-sec-codeBuildPrePostProcess:

Pre-processing and Post-processing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Before being compiled, all Fortran source files are passed through a tree-based preprocessor. The functionality of this preprocessor is described in Section :galacticus-ref:`sourceTreePreprocessor`. The preprocessor is invoked on each source file by the ``preprocess.py`` script, which takes a ``source/*.F90`` file as input and outputs a preprocessed file ``$(BUILDPATH)/*.p.F90`` (written only-if-changed — see :galacticus-ref:`buildUpdateFiles`), together with a ``*.p.F90.lmap`` line-map sidecar. Each ``.lmap`` record has the form::

   !--> <original-line> <preprocessed-line> "<original-source-file>"

marking the start of a run of lines in the preprocessed file that maps back to the given original location. The full set of source-tree process hooks is registered by importing ``Galacticus.Build.SourceTree.Process.all`` — every driver that runs the preprocessor imports this one module, so a new Process submodule is added in exactly one place.

Every Fortran source file can be preprocessed, without compiling anything, with ``make preprocess``. Preprocessing needs only ~100 MB per process, whereas compiling the large generated ``_class`` units can take gigabytes each, so a build limited by memory can preprocess at much higher parallelism than it compiles — for example ``make -j$(nproc) preprocess`` followed by ``make -j4 Galacticus.exe``, as the CI builds do. Pass the same build options (e.g. ``DEBUGGING=yes``) to both commands, since they select the build directory and the build configuration.

.. _manual-sec-buildPreprocessorSources:

Because the preprocessor is itself a Python program, the Fortran it emits depends on ``preprocess.py`` and on every first-party module that script imports — the source-tree parser, all of the ``Process`` hooks, the node-component generator, and so on — just as much as it depends on the Fortran input. Make cannot see that dependency, since the closure is discovered by Python's import machinery rather than declared anywhere, so ``scripts/build/preprocessorSources.py`` computes it: it walks the import graph statically (using ``ast``, so nothing is imported and no side effects are triggered), resolving module names against ``python/`` and against the directory of the entry-point script, and writes ``$(BUILDPATH)/preprocessorSources.digest`` — one MD5 per file in the closure — only-if-changed (see :galacticus-ref:`buildUpdateFiles`). The three preprocessing rules take that digest as a prerequisite.

The two granularities are deliberately different. The *digest rule* is triggered by any Python source at all, because the closure can only be known by inspecting the imports. The *digest itself* covers only the closure, so re-running the preprocessor over every source file — the expensive consequence — follows only from editing a module the preprocessor really uses; editing, say, an analysis script recomputes the digest, finds it unchanged, and stops there. Run ``./scripts/build/preprocessorSources.py <galacticusPath> --list`` to print the closure.

Unlike the source-scanning rules above, this rule does **not** list the directories containing its prerequisites. Those rules use directory mtimes to notice a *deleted* source, but the interpreter writes ``__pycache__`` into every directory it imports from — including during the build's own ~1800 ``preprocess.py`` invocations — so listing them would bump their mtimes mid-build and leave the rule permanently out of date, re-running its recipe on every build. And not only on every build: because the preprocessed ``_class.p.F90`` is a prerequisite of the generated ``Makefile_Use_Dependencies``, this digest is remade inside make's *makefile-remaking* phase, so a rule that re-arms itself there runs again in every restart pass. Nothing is lost by omitting them: deleting a module the preprocessor imports fails loudly at the next ``preprocess.py`` run, and deleting one it does not import changes nothing to catch.

Without this, editing a generator and rebuilding regenerated nothing: make reported success, the binary relinked, and the stale preprocessed Fortran was compiled — which also made "change a generator, rebuild, and diff the generated code", the natural way to verify a code-generation change, report a false "no change".

Unless ``CONSOLIDATE_USES=no``, the ``%.o`` rule first runs ``consolidateUses.py`` (see :galacticus-ref:`buildKnobs`) on the preprocessed source, and compiles its output, ``*.pc.F90``. Its line numbers are those of the ``*.p.F90``, and file names in the diagnostics are rewritten to the ``*.p.F90``, so the steps below apply unchanged.

Output from the compiler is captured to a diagnostics file and fed through the ``postprocess.py`` script, which:

* uses the ``.lmap`` to translate line numbers in errors and warnings from the preprocessed source back to the original source;
* filters out known-spurious warnings (e.g. GCC `PR86117 <https://gcc.gnu.org/bugzilla/show_bug.cgi?id=86117>`_ "used uninitialized" warnings) and warnings suppressed by ``!$GLC`` markers (see :galacticus-ref:`buildMarkers`);
* exits immediately when the compiler produced no diagnostics (the common case).

.. _manual-sec-buildStatusPropagation:

Diagnostics are written to a file and postprocessed *after* capturing the compiler's exit status — not piped — because in a pipeline the recipe's status would be the postprocessor's, and a hard compiler failure that emits no recognizable error line (an internal compiler error, a segfault, an out-of-memory kill) would be reported as success. The recipe fails if either the compiler or the postprocessor reports failure. Link steps are handled identically, with ``postprocessLinker.py`` filtering irrelevant static-link warnings and flagging ``undefined reference`` / ``ld returned N exit status`` diagnostics as a second line of defense. The ``profiler.sh`` wrapper SHELL used by ``compileprof`` builds likewise propagates the wrapped command's exit status.

.. _manual-sec-buildLibraryInterface:

The Shared-Library Interface
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Library builds (``LIBRARY=yes``) generate C-interoperable Fortran wrappers, and a Python ``ctypes`` interface, for every ``functionClass`` registered in ``source/libraryClasses.xml``:

``scripts/build/libraryInterfaces.py``
   The generator. Parses each implementation file once, classifies every constructor and method argument/return type against the rules in ``python/LibraryInterfaces/Classification.py`` (skipping, with a warning, anything the pipeline cannot translate), and emits: ``$(BUILDPATH)/libgalacticus.Inc`` (the library's initialization core), per-class wrapper units ``$(BUILDPATH)/libgalacticus/<class>.F90`` plus per-implementation constructor wrappers ``<class>__<impl>.F90`` (split so gfortran gets small compilation units), and the Python interface ``galacticus.py``. Wrapper units are written only-if-changed, so catalog changes recompile only genuinely affected wrappers.

``scripts/build/libraryInterfacesDependencies.py``
   Enumerates the generated wrapper units and writes ``$(BUILDPATH)/Makefile_Library_Dependencies`` with their preprocess/compile rules (mirroring the main ``%.o`` recipe) and the aggregate ``libgalacticus_classes.d``.

``scripts/build/libraryInterfacesAudit.py``
   A *manual* coverage-planning tool (invoked by nothing in the Makefile or CI): reports, for every ``functionClass`` in the source tree, whether it is ready to be registered in ``libraryClasses.xml``, blocked by a missing dependency, or blocked by an unsupported argument/return type. Because it imports the same ``Classification`` rules as the generator, its verdicts track the generator by construction.

Because the generators are slow, they are activated only for library builds.

Parameter Catalog and Schema
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Separate from the compile path, the build can generate machine-readable descriptions of every ``functionClass`` implementation's input parameters:

``make parameters-catalog``
   Runs ``scripts/build/parameterCatalog.py`` to produce ``$(BUILDPATH)/parameters.catalog.json`` — names, inferred types, defaults, and nesting for every parameter. Consumed by parameter-file validation tooling; CI checks its provenance coverage with ``parameterCatalogCheck.py``.

``make parameters-schema``
   Runs ``scripts/build/parameterSchema.py`` to regenerate the committed editor-assistance schema ``schema/parameters.xsd`` from the catalog; CI checks that it is up to date. ``parameterValidate.py`` validates parameter files against the catalog (used by CI and the migration tooling).

Build Files
~~~~~~~~~~~

All files involved in the build process are summarized below.

Scripts (all under ``scripts/build/``):

``buildProfiler.py``
   Generates an HTML report from a ``compileprof`` build log (see Section :galacticus-ref:`buildProfiling`);

``buildProfileHistory.py``, ``buildProfileHistory.html``
   Add the summary of a build to the build history, and display the history (see Section :galacticus-ref:`buildProfiling`);
``buildProfileCompare.py``
   Compares the build of a pull request with the build of master it was merged onto (see Section :galacticus-ref:`buildProfiling`);

``codeDirectivesParse.py``
   Discovers and parses directives embedded in source files. Generates ``make`` rules for the resulting dependencies (in ``Makefile_Directives``) and a file providing a mapping of which files contain each directive (``directiveLocations.xml``);

``deepCopyActions.py``
   Catalogs every derived type participating in a ``deepCopyActions`` directive (see :galacticus-ref:`buildDiscovery`);

``enumerateOpenMPCriticalSections.py``
   Enumerates named OpenMP critical sections (see Section :galacticus-ref:`buildOpenMPCritical`);

``findExecutables.py``
   Discovers (and generates rules for) files which generate executables (see Section :galacticus-ref:`buildExecutables`);

``includeDependencies.py``
   Discovers (and generates rules for) dependencies between files arising from the use of "``include``" statements (see Section :galacticus-ref:`buildIncludeDeps`);

``libraryDependencies.py``
   Determines the set of libraries that must be linked with each executable (from its ``.fl`` files and the dependency graph in ``Galacticus.Build.Libraries``), and ensures they are ordered correctly for static linking;

``libraryInterfaces.py``, ``libraryInterfacesDependencies.py``, ``libraryInterfacesAudit.py``
   Generate (and audit coverage of) the shared-library interface (see Section :galacticus-ref:`buildLibraryInterface`);

``consolidateUses.py``
   Consolidates the procedure-level ``USE`` statements of a preprocessed source into its specification part before it is compiled (see ``CONSOLIDATE_USES`` in Section :galacticus-ref:`buildKnobs`);

``moduleDependencies.py``
   Discovers (and generates rules for) dependencies of module files on their source file statements (see Section :galacticus-ref:`buildModulesProvided`);

``parameterCatalog.py``, ``parameterCatalogCheck.py``, ``parameterSchema.py``, ``parameterValidate.py``
   Generate and validate the typed parameter catalog and editor schema;

``parameterDependencies.py``
   Determines all parameters upon which a given executable depends (see Section :galacticus-ref:`parameterDependencies`);

``postprocess.py``, ``postprocessLinker.py``
   Postprocess compiler and linker diagnostics (see Section :galacticus-ref:`codeBuildPrePostProcess`);

``preprocess.py``
   Preprocesses Fortran source code to provide various extended functionality (see Section :galacticus-ref:`codeBuildPrePostProcess`);

``preprocessorSources.py``
   Digests the Python sources implementing the preprocessor, so that editing one re-preprocesses the Fortran (see Section :galacticus-ref:`buildPreprocessorSources`);

``profiler.sh``
   SHELL wrapper used by ``compileprof`` builds to time every recipe (see Section :galacticus-ref:`buildProfiling`);

``sourceDigests.py``
   Computes per-type source MD5 digests for state-file validation (see Section :galacticus-ref:`buildSourceDigests`);

``stateStorables.py``
   Catalogs functionClasses, their implementations, and stateStorable types (see :galacticus-ref:`buildDiscovery`);

``staticRelinker.py``
   CI-only helper (macOS static builds): re-runs a logged link command with system dynamic libraries hidden so static archives are picked up;

``useDependencies.py``
   Discovers (and generates rules for) dependencies between files originating from module ``use`` statements (see Section :galacticus-ref:`buildModulesUsed`).

Generated files (all under ``$(BUILDPATH)`` unless noted):

``Makefile_All_Execs``
   Rules for building each executable — generated by ``findExecutables.py`` (see Section :galacticus-ref:`buildExecutables`);

``Makefile_Component_Includes``
   Dependencies of the ``nodeComponent`` class hierarchy module (``objects/nodes/_class``) on the per-implementation ``bound_functions`` include files; written by the component generator as ``_class.F90`` is preprocessed (see Section :galacticus-ref:`codeBuildIncludeDirectives`);

``Makefile_Config_*``
   Feature-availability probe results (see :galacticus-ref:`buildConfigProbes`);

``Makefile_Directives``
   Extra build dependencies implied by ``functionClass`` and ``componentBuilder`` directives (see Section :galacticus-ref:`buildDiscoveryDirectives`);

``Makefile_Include_Dependencies``
   Dependencies of source files on files included via "``include``" statements — generated by ``includeDependencies.py`` (see Section :galacticus-ref:`buildIncludeDeps`);

``Makefile_Library_Dependencies``
   Preprocess/compile rules for the generated library wrapper units (library builds only; see Section :galacticus-ref:`buildLibraryInterface`);

``Makefile_Module_Dependencies``
   Rules which describe how to build module files from their source files (see Section :galacticus-ref:`buildModulesProvided`);

``Makefile_Use_Dependencies``
   Dependencies between source files originating from module ``use`` statements (see Section :galacticus-ref:`buildModulesUsed`);

``directiveCatalogs.stamp``
   Timestamp of the last directive-catalog run (see :galacticus-ref:`buildIncremental`);

``directiveLocations.xml``
   A map of which files contain each code directive (see Section :galacticus-ref:`buildDiscoveryDirectives`);

``stateStorables.xml``, ``deepCopyActions.xml``
   Catalogs read by the preprocessor when generating state-store and deep-copy code (see :galacticus-ref:`buildDiscovery`);

``openMPCriticalSections.xml``, ``openMPCriticalSections.count.inc``, ``openMPCriticalSections.enumerate.inc``
   The named-critical-section enumeration (see Section :galacticus-ref:`buildOpenMPCritical`);

``*.d``
   Lists of dependencies on object files, accumulated to find the final set of files which must be linked to build each executable;

``*.m``
   Lists of modules provided by each object file, used when testing whether modules have been updated (see :galacticus-ref:`buildIncremental`);

``*.fl``
   Lists of libraries upon which each object file depends (one name per line), used to determine the final set of libraries to link;

``*.gv``
   Lists of source files upon which each file depends, used in the construction of :term:`GraphViz` representations of file dependencies;

``*.p.Inc`` / ``*.inc``
   Preprocessor-intermediate / fully-processed include files generated from ``source/*.Inc`` files (e.g. the per-implementation ``bound_functions.Inc`` sources). The intermediate is deliberately named ``.p.Inc`` rather than ``.Inc``: the latter would differ from the processed ``.inc`` only by case and the two collide on case-insensitive filesystems (macOS APFS);

``*.p.F90``
   Preprocessed Fortran source files;

``*.p.F90.lmap``
   Line maps from preprocessed back to original sources (see Section :galacticus-ref:`codeBuildPrePostProcess`);

``*.up``
   Update sentinels recording when a generator last ran (see :galacticus-ref:`buildUpdateFiles`);

``preprocessorSources.digest``
   MD5s of the Python sources implementing the preprocessor (see Section :galacticus-ref:`buildPreprocessorSources`);

``*.blob``, ``*.md5.blob``
   Per-file pickle caches used by the cataloging and metadata scripts (see :galacticus-ref:`buildBlobCaches`);

``*.md5``, ``*.md5c``
   Per-source digest sidecar caches (see Section :galacticus-ref:`buildSourceDigests`);

``<stem>.parameters.F90``
   Generated ``knownParameterNames`` subroutine for an executable (see Section :galacticus-ref:`parameterDependencies`);

``<stem>.md5s.c``
   Generated per-type source-digest definitions for an executable (see Section :galacticus-ref:`buildSourceDigests`);

``libgalacticus.Inc``, ``libgalacticus/``, ``galacticus.py`` (repository root)
   The generated shared-library interface (see Section :galacticus-ref:`buildLibraryInterface`).

.. _manual-sec-buildProfiling:

Profiling the Build
~~~~~~~~~~~~~~~~~~~

Tooling is provided to help profile the build process. This is useful to identify bottlenecks during build. Profiling can be switched on using the ``BUILDPROFILE`` build option. For example:

.. code-block:: none

   make -j16 BUILDPROFILE=yes Galacticus.exe >& build.log

Every command run by ``Make`` will be timed, its peak memory usage measured, and the results output. In the above these outputs are collected to the ``build.log`` file. Result lines have the form::

   ++Task: {<start>|<stop>|<maxRSS>} '<command>'

with RFC 3339 start/stop times (with microseconds where ``date`` supports them, as GNU ``date`` does, and whole seconds otherwise) and the peak resident set size in kilobytes (:math:`-1` when memory usage could not be measured, for example because GNU ``time`` is unavailable). A recipe line continued over several lines (with ``\``) is reported on one line. This format is the contract between ``profiler.sh`` (producer) and ``buildProfiler.py`` (consumer); ``buildProfiler.py`` also reads logs written before these two changes, taking a command whose stop time is before its start time (as in some logs written with the ``date`` of uutils coreutils, whose ``%6N`` drops leading zeros; ``profiler.sh`` now avoids this) to take no time. Each task is given a short name and a kind (``preprocess``, ``compile``, ``link``, the name of another build script, or ``other``), found from its command: a compile or link is named by its output file. While you can look through these manually a script is provided that generates a report from these timing data as a web page. For example:

.. code-block:: none

   ./scripts/build/buildProfiler.py build.log profile.html --durationMinimum 10 --jobs 4 --memoryLimit 16

will parse timing data from ``build.log`` and generate a web page ``profile.html`` showing the results. The page is self-contained (its data are embedded in it, and it needs no external libraries), so it can be opened directly from disk. The options are:

``--durationMinimum``
   the shortest duration (in seconds) of the commands listed in the report's table of costliest commands. It affects only that list (where the shorter commands of each kind are gathered into one row): the build's parallelism, the costs of commands, and its memory use are all found from every command;

``--jobs``
   the number of parallel make jobs (``-j``) of the build, drawn as a limit on the number of commands running;

``--memoryLimit``
   the memory (in GB) of the machine which ran the build, drawn as a limit on the memory used;

``--makeDatabase``
   make's database for the build, from which the dependencies between commands, and so the critical path (see below), are found. Print it once the build is done, from the same directory and with the same options, with ``make -pq Galacticus.exe > makeDatabase.txt`` (``-q`` runs no recipes). The database includes the environment, so do not publish it;

``--detail LABEL=VALUE``
   a detail of how the build was made, shown at the top of the report and recorded in the summary (e.g. ``--detail "Runner=ubuntu-latest"``). It may be given more than once. The report finds the Fortran compiler, the options given to every Fortran compile of an object, and the further options given to the link from the build's commands; a detail with the same label (e.g. ``Compiler``, to give the compiler's version) replaces what was found.

The report begins with the details of the build, then lists the total time taken for the build, the number of commands, the mean and greatest number of them running together, an estimate of the peak memory used by the build, the length of the critical path, the time for which a single command ran, and the costliest command (see below). The peak memory is the greatest sum of the peak memory of all commands running together, so is an upper bound, since their peaks need not coincide.

Next is a timeline of the build, in three panels sharing a time axis:

* the number of commands running: the mean over short intervals (filled) and the greatest (line), against the job limit;
* the summed peak memory of the commands running, against the machine's memory;
* the commands themselves, packed into lanes (as few as the most commands running together) and colored by kind. Shell commands of kind ``other`` shorter than 0.05 seconds (most of a build's commands) are not drawn, but are counted in the panels above.

Scroll to zoom about the pointer, drag to pan, and double-click (or use the button) to reset. Hovering over a command shows its name, kind, times, cost, peak memory and (for commands of 1 second or more) its full command line; hovering elsewhere shows the number of commands running and the memory in use. The page's address records the time range shown (as ``#<start>-<end>``, in seconds), so a link can show a chosen part of the build. Where the critical path is known, a check box outlines its commands.

A scatter plot then shows the peak memory of each command drawn on the timeline against its duration (on a logarithmic axis). With ``--jobs`` and ``--memoryLimit`` a dashed line marks the machine's memory divided by the job limit: commands above it could not all run at once at that limit, so are the ones to watch as the job limit is raised. Clicking a command shows it on the timeline.

A section on bottlenecks follows. With ``--makeDatabase`` it gives the critical path: the longest chain of commands each of which needs the one before, which, with commands taking as long as they did, sets the shortest time in which the build could finish however many jobs ran. Each target (an object, a preprocessed source, an executable, or a makefile made by a build script) is linked to the commands which make it (a link's recipe also runs build scripts, and compiles objects of its own, which are counted with it), and its dependencies are its nearest prerequisites made by commands, found by following the prerequisites which no command makes, such as module files. The build begins by remaking the makefiles which make reads, and then restarts: that prelude is taken to last as long as it did. The section also gives build times simulated at several numbers of jobs, in make's order (running first, of the commands ready, those which make started first) and critical path first, with the peak memory each would need (make does not limit memory) and, with ``--memoryLimit``, the time had commands been held back to keep within the machine's memory, as a memory-aware scheduler would. The simulation takes each command to last as long, and use as much memory, as it did, and assumes a free core for each job. It then lists the commands of the critical path, with how long each waited for a free job. Shell commands which make no known target (most of a build's commands, though little of its time) are left out of the graph and the simulation. The section then gives the time for which a single command ran and, with ``--jobs``, the time for which fewer commands than the job limit ran and the share of job slots left unused, and lists the commands which ran alone longest.

Next, the cost of compiling and preprocessing the sources of each top-level source directory, with its costliest subdirectories, shows where in the code the build time goes.

Each command is assigned a "cost", :math:`\chi`. This is defined as:

.. math::

   \chi = \int_{t_\mathrm{start}}^{t_\mathrm{end}} \frac{\mathrm{d}t}{N(t)},

where :math:`t_\mathrm{start}` and :math:`t_\mathrm{end}` are the start and end times of the command, and :math:`N(t)` is the number of commands running in parallel at time :math:`t`. The costs of all commands sum to the time during which any command was running, so a command's cost is its share of the build's wall time. Cost is therefore higher for commands which run longer and for commands which are executed with less parallelism. The report ends with a table of the commands listed, from most to least costly, and of the 25 most memory-hungry commands. Peak memory is measured by GNU ``time``, so for a link using ``-flto=jobserver`` it is that of the largest single process, not the sum of its parallel jobs.

The CI builds run the profiler with the limits of the runner. The report of each build of master is published at ``dev/bench/meta/buildProfile.html`` on the project's GitHub Pages site, and the report and raw log of every CI build are kept as the ``build-profile`` and ``build-log`` artifacts.

The report also links to the build history, at ``dev/bench/meta/buildProfileHistory.html`` on the same site, which charts, over the builds of master, the build time (and the critical path, where it was found), the estimated peak memory, the mean number of commands running, and the share of the build time taken by each kind of command. It lists the commands whose duration or peak memory changed most since the previous build, and charts the duration and peak memory of any one command over the builds. Its data are in ``buildProfileHistory.json`` beside it. With the ``--summary <file>`` option ``buildProfiler.py`` writes a summary of a build (its totals, its sums by kind of command and by source directory, the length of its critical path, the time for which a single command ran, and the commands worth following from build to build: those of 5 seconds or more, of 1 GB or more, or among its 30 costliest), recording the commit and CI run given by the ``--commit`` and ``--runUrl`` options. For each build of master the CI/CD workflow adds this summary to the history with ``scripts/build/buildProfileHistory.py``, which keeps the most recent 1000 builds. For each pull request, the CI/CD workflow compares the summary of its build with that of the build of master it was merged onto (or, if that has not been recorded, the latest build of master), using ``scripts/build/buildProfileCompare.py``, and posts the comparison as a comment on the pull request, updated on each run: the totals side by side, the tasks whose duration (by 2 seconds and 20% or more) or peak memory (by 100 MB and 10% or more) changed most, and the tasks of 5 seconds or more in one build which took less than that in the other. Only builds measured in full, with the same number of jobs, are compared.

A historical note
~~~~~~~~~~~~~~~~~

The build scripts were ported file-by-file from Perl originals in 2026. The Perl sources were removed in commits ``5278aadf8`` and ``33dfc7939`` and remain retrievable from git history. Comments in the Python code do not cite the Perl originals; where the port deliberately preserved non-obvious behavior (for example, to keep generated code or build caches stable), the constraint is documented in place, in its own terms. Consult the removed Perl sources via git history if you need to trace the origin of such a behavior.
