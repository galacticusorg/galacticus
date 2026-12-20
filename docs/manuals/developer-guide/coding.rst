.. _manual-sec-coding:

Coding Galacticus
=================

.. _manual-sec-styleConventions:

Style Conventions
-----------------

The following conventions are used throughout the Galacticus source code.

Variable names
~~~~~~~~~~~~~~~

* Variable names use ``camelCase``.
* Variable names should be descriptive: ``massStellarDisk`` is preferred over ``m`` or ``mass``.

For a variable that is set via an input parameter, the internal variable name should match the parameter name (this allows the automatic generation of descriptor functions). If the parameter name clashes with the name of a method of the class, append an underscore to the internal variable name. For example, the ``stellarFeedbackOutflowsPowerLaw`` class has a method ``velocityCharacteristic`` and also reads a parameter of the same name, so the corresponding internal variable is named ``velocityCharacteristic_``.

.. _manual-sec-namingConventions:

Naming conventions
~~~~~~~~~~~~~~~~~~

The conventions below apply across the API — class, implementation, parameter, method, module, procedure, and file names. Several long-standing, deliberate exceptions are recorded here as well, so that they are not repeatedly re-flagged as defects by naming audits.

Spelling
^^^^^^^^

US spelling is used throughout — in identifiers, in prose, and in parameter names and values. Write ``modeling``, ``modeled``, ``fueled``, ``catalog``, ``normalize``, ``initialize``, ``behavior``, ``color``, ``center``, and ``neighbor`` rather than their British forms.

``aux/words.dict`` is the dictionary used by the documentation spelling builder. It is for *technical terms* that a general dictionary does not know (``halofit``, ``Lorentzian``, ``deprojected``); it must not be used to whitelist British spellings. Proper names — of people (``Storey``), simulations, or codes — belong there too, and are a common source of false positives in automated spelling scans.

Class and implementation names
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* ``functionClass`` names are ``lowerCamelCase`` (``darkMatterProfileDMO``, ``coolingRate``).
* An implementation name is its class name followed by an ``UpperCamelCase`` suffix naming the implementation: ``darkMatterProfileDMONFW``, ``coolingRateWhiteFrenk1991``. This is required, not merely conventional — the code generator relies on it.

Because a Fortran identifier may be at most 63 characters, a small number of implementation names carry vowel-stripped abbreviations (for example ``criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt``). These are unavoidable given the length limit, but they are *not* a style to imitate: prefer a shorter, readable suffix, and abbreviate only when the full name would exceed the limit. Note that these abbreviations are user-visible, since the suffix is the value used to select the implementation in a parameter file.

Parameter names
^^^^^^^^^^^^^^^

* Parameter names are ``lowerCamelCase``, matching the internal variable name (see *Variable names* above).
* **Word order is noun-first, qualifier-second**: ``radiusVirial``, ``massStellar``, ``timeMinimum``, ``massHaloMinimum`` — not ``virialRadius``, ``stellarMass``, or ``haloMassMinimum``. This groups related quantities together when parameters are listed alphabetically. Established physics terms that read as a single concept (``scaleHeight``, ``scaleLength``, ``peakHeightExponent``) are exempt.
* Boolean parameters should read as predicates. Two forms are accepted:

  * a verb prefix — ``includeBaryonGravity``, ``useFittingFunction``, ``allowNegativeCGMMass``, ``applySubsamplingWeights``;
  * a predicate suffix — ``convergenceFailureIsFatal``, ``mainBranchOnly``, ``accretionNegativeAllowed``.

  A bare noun or adjective (``dimensionless``, ``fast``, ``forward``, ``extendedStatistics``) does not read as a question and should be avoided in new code.

Two groups of parameter names are deliberately **not** ``lowerCamelCase``, and are correct as they stand:

* **Cosmological parameters written as their conventional symbols**: ``OmegaMatter``, ``OmegaBaryon``, ``OmegaDarkEnergy``, ``OmegaCurvature``, ``OmegaRadiation``, ``HubbleConstant``. The corresponding ``cosmologyParameters`` methods share these names, and are the reason a handful of methods are ``UpperCamelCase``.
* **Fitting-formula coefficients written as the symbols used in the source paper**: ``A``, ``B``, ``C``, ``alpha_0``, ``alpha_z``, ``M_0``, ``epsilon_lna``, ``sigma_8``. Preserving the paper's notation lets the implementation be checked against its reference, which outweighs uniformity here. Use this form only where the name genuinely mirrors a published symbol, and cite the paper in the ``<description>``.

Method names
^^^^^^^^^^^^

Method names are ``lowerCamelCase`` and should follow the same noun-first order as parameters — ``rateMassLoss``, ``rateAccretion``, ``gradientTemperatureLogarithmic``.

Where a concept already exists as a method on another class, match the existing name rather than introducing a second spelling of the same idea. Three concepts currently exist under both orders, and should converge on the noun-first form as those classes are next revised:

.. list-table::
   :header-rows: 1
   :widths: 26 34 26 34

   * - Noun-first (preferred)
     - Classes
     - Verb/adjective-first
     - Classes
   * - ``rateMassLoss``
     - ``ramPressureStripping``, ``stellarWinds``, ``tidalStripping``
     - ``massLossRate``
     - ``satelliteTidalStripping``, ``satelliteEvaporationSIDM``
   * - ``rateAccretion``
     - ``blackHoleAccretionRate``
     - ``accretionRate``
     - ``accretionHalo``, ``accretionHaloTotal``
   * - ``gradientTemperatureLogarithmic``
     - ``coolingTime``
     - ``temperatureGradientLogarithmic``
     - ``kinematicsDistribution``

Renaming a method is an internal change — method names do not appear in parameter files — but it touches every caller, so it is best done as part of other work on the class rather than as a standalone sweep.

The ``UpperCamelCase`` cosmological methods noted above are the sole exception to ``lowerCamelCase``.

Modules, procedures, and files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* **Modules** use ``Upper_Snake_Case``: ``Dark_Matter_Profiles_DMO``, ``Numerical_Integration``.
* **Procedures** use ``lowerCamelCase`` in new code. A large body of older code — concentrated in ``source/objects/`` and ``source/utility/`` — uses ``Upper_Snake_Case`` (``Abundances_Get_Metallicity``). Both are accepted; the older style is not a defect and is not worth a mass rename, but new procedures should be ``lowerCamelCase``.
* **File names** describing a concept use lower ``snake_case``: ``cosmic_microwave_background.F90``, ``nuclear_star_clusters.F90``, ``radius_velocity_maximum.F90``. Directory names follow the same style.
* Files named for a **proper noun** — a model, code, or author — keep that noun's own capitalization: ``NFW.F90``, ``Einasto.F90``, ``Zhao1996.F90``, ``RecFast.F90``. Where the name combines *several* authors, camel-case them together and do not use hyphens: ``DiemerKravtsov2014.F90``, not ``Diemer-Kravtsov2014.F90``. Both spellings are currently present in the tree (``dark_matter_profiles/structure/concentration/Diemer-Kravtsov2014.F90`` alongside ``dark_matter_profiles_DMO/accretion_flow/DiemerKravtsov2014.F90``); the form without hyphens is the one to use in new files. File names are not user-facing, so existing hyphenated names are left as they are rather than renamed.

Variable declarations
~~~~~~~~~~~~~~~~~~~~~~~

Declare at most two variables per line, using continuation lines for more. Instead of:

.. code-block:: fortran

    logical, intent(  out) :: diskRequired, spheroidRequired, radiusVirialRequired, radiusScaleRequired

write:

.. code-block:: fortran

    logical, intent(  out) :: diskRequired        , spheroidRequired   , &
         &                    radiusVirialRequired, radiusScaleRequired

Like ``use`` blocks, a run of declarations is laid out as a table so that it can be scanned down a column. The conventions are:

* The intrinsic type, its parenthetical (kind specifier, type name, ``len=``), the ``::`` and the variables each occupy a column, whose width is shared by every declaration in the run. A declaration with no parenthetical still leaves room for one, so its ``::`` lines up with the rest.
* The intrinsic is padded before the bracket opens — ``double precision``, ``type            (treeNode)`` — rather than the padding going inside the brackets.
* In a new block, attributes occupy positional columns: whichever attribute comes first on a row sits in the first attribute column, so one column may hold ``pointer`` on one row and ``intent(inout)`` on the next, sized to the wider. In an existing block, follow the layout which it already has. Many blocks give ``intent``, for example, a column of its own, which is left blank by declarations that have none.
* Attributes are written in a canonical order — ``intent``, ``pointer``, ``allocatable``, ``dimension``, ``target``, ``optional``, ``parameter``, ``save``, ``value``, ``public``, ``private``, then anything else alphabetically. Fortran attaches no meaning to the order; fixing one is what lets a given attribute reliably land in the same column.
* The argument of ``intent`` is padded to the width of the longest spelling, so that ``intent(in   )``, ``intent(inout)`` and ``intent(  out)`` form one column.
* At most two variables per row, aligned in columns, with any ``=`` or ``=>`` initializer aligned down each column. Continuation rows carry ``&`` five columns in from the block indent.
* A declaration needed only under OpenMP carries the ``!$`` sentinel; unconditional declarations in the same run are indented three further columns so the intrinsic types still line up.
* Padding inside the brackets of ``dimension`` depends on context, and is added by hand where it is useful: ``dimension(:,:  )`` beside a ``dimension(:,:,:)`` shows that the two arrays share their first two indices.
* Rows hold fewer variables where two would push the line past 220 columns, which is about what can be read on a monitor 1920 pixels wide. This applies to all code. Documentation is wrapped at 132 columns.

For example:

.. code-block:: fortran

       type            (treeNode), intent(inout)                            :: node
       double precision          , intent(in   ), allocatable, dimension(:) :: radii
       logical                   , intent(  out)                            :: isComputed
       double precision                                                     :: massStellar        , massGas              , &
         &                                                                     radiusScale        , velocityVirial
       integer                                                              :: i
    !$ integer                                                              :: threadCount
       logical                                                              :: converged  =.false., iterating     =.true.

A comment or a ``#ifdef`` between two runs of declarations does not break the alignment — the columns span it. Align only the declarations which you add or change, and the rest of their block if it must move to make room: realigning other code hides a change among unrelated ones. To do this automatically, run ``formatDeclarations.py`` with ``--base`` (see :ref:`manual-sec-formatChangedLines`).

Module ``use`` statements
~~~~~~~~~~~~~~~~~~~~~~~~~

Blocks of ``use`` statements are laid out as a table, so that the module names and the symbols imported from them can be scanned down a column. The conventions are:

* Every ``use`` carries an explicit ``::`` and an ``only`` clause naming the symbols imported. One statement per module.
* Within a block, the ``use``, ``::`` and ``, only :`` tokens are vertically aligned, which means module names are padded to the width of the longest.
* At most four symbols per row, using continuation lines for more — but fewer per row where four would push the line past 220 columns. Continuation rows carry ``&`` five columns in from the block indent.
* Symbols are sorted alphabetically and aligned in columns whose widths are shared across the entire block. The sort is case-sensitive, which groups ``Capitalized_With_Underscores`` procedure names ahead of ``camelCase`` types and variables.
* Modules imported with the ``intrinsic`` attribute come first, keeping their order relative to one another.
* A ``use`` needed only under OpenMP carries the ``!$`` sentinel. Every statement still begins at the block's own indent, so the sentinel sits out to the left of the ``use`` keyword; the three columns it occupies are made up after the module attributes, keeping the ``::`` column aligned across the block.
* A ``use`` guarded by a preprocessor conditional keeps its own ``#ifdef``/``#endif`` wrapper.

For example:

.. code-block:: fortran

    use, intrinsic    :: ISO_C_Binding     , only : c_size_t
    use               :: Error             , only : Error_Report
    use               :: Display           , only : displayIndent         , displayMessage, displayUnindent, displayVerbositySet, &
         &                                          verbosityLevelStandard
    use               :: ISO_Varying_String, only : assignment(=)         , varying_string
   #ifdef USEMPI
    use               :: MPI_Utilities     , only : mpiBarrier            , mpiSelf
   #endif
    !$ use            :: OMP_Lib           , only : OMP_Get_Max_Threads

As with declarations, align and sort only the statements which you add or change. To do this automatically, run ``formatModuleUses.py`` with ``--base`` (see :ref:`manual-sec-formatChangedLines`).

Constants
~~~~~~~~~

* Floating-point constants must be written as explicitly double precision: use ``7.0d0`` rather than ``7.0``.
* Avoid arbitrary "magic" numbers in the code. Instead of ``3.2408d-14``, define a descriptively named constant so that its meaning is clear:

  .. code-block:: fortran

     double precision, parameter :: importantPhysicalConstant=3.2408d-14

* Constants that convert between units should be named ``unitAToUnitB``, meaning that multiplying a quantity in ``unitA`` by ``unitAToUnitB`` yields the quantity in ``unitB`` (for example ``metersToAngstroms`` :math:`=10^{10}`).
* The unit system in which a defined constant is expressed is indicated by a suffix; see :ref:`manual-sec-definedConstants` and the *Indicating Units of Defined Constants* section below.

Comments
~~~~~~~~

* Documentation comments — the ``!!{RST ... !!}`` blocks and the ``<description>`` elements of embedded directives (whose enclosing element carries ``docformat="rst"``) that are rendered into this documentation — are written in reStructuredText (the codebase migrated from its older LaTeX dialect to reStructuredText for ReadTheDocs). Comments *outside* such blocks should avoid markup and prefer Unicode symbols where helpful — e.g. ``! km s¯¹`` rather than ``! km s^{-1}``.
* Where a line of code implements an equation or model from a paper, cite it in a comment, preferably linking to the NASA ADS entry:

  .. code-block:: fortran

     ! Critical mass model from Author1 & Author2 (2015; http://.......).

* Cite papers in class ``<description>`` elements too, using the ``sphinxcontrib-bibtex`` roles — ``:cite:t:`key``` for a textual citation ("Author (Year)") and ``:cite:p:`key``` for a parenthetical one ("(Author Year)") — and add the corresponding entry to ``docs/Galacticus.bib``. The preferred workflow is to add the NASA ADS record to the Galacticus `Zotero library <https://www.zotero.org/groups/16170/galacticus/library>`_ and export it to ``docs/Galacticus.bib`` (it is then included automatically in the documentation bibliography).

Node Class Hierarchy Builder
----------------------------

The hierarchy of classes describing a merger tree node and its galaxy (i.e. ``treeNode``, ``nodeComponent``, ``nodeComponentBasic``, ``nodeComponentBasicStandard``, etc.) are built automatically to realize the set of component implementations and properties specified in source files.

.. _manual-sec-nodeBuilderVariableDefinitions:

Variable Definitions
~~~~~~~~~~~~~~~~~~~~

Throughout the node objects builder code, Fortran variables are defined using a common specification. This is a Python ``dict`` containing the following entries:

``intrinsic``
   a string specifying the intrinsic Fortran type (``integer``, ``logical``, ``real``, ``double precision``, ``complex``, ``double complex``, ``type``, ``class``, ``procedure``);

``type``
   *[optional, except for type and class intrinsics]* a string specifying the type of the variables;

``attributes``
   a list of strings specifying all attributes of the variables;

``variables``
   a list of strings giving the names of the variables.

For example, rank-1, long integer arguments which will not be modified in their function would be specified as:

.. code-block:: none

   {
       'intrinsic':  'integer',
       'type':       'kind_int8',
       'attributes': ['dimension(:)', 'intent(in)'],
       'variables':  ['argument1', 'argument2'],
   }

The ``build`` Data Structure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``build`` data structure (a Python ``dict``) is used to accumulate all objects, variables, interfaces, and functions needed to build the class hierarchy used to represent nodes and components in Galacticus. The build pipeline lives under ``python/Galacticus/Build/Components/`` and is driven by the ``componentBuilder`` source-tree process hook (``python/Galacticus/Build/SourceTree/Process/ComponentBuilder.py``); sub-modules register hooks that mutate ``build`` during a sequence of named phases (``preValidate``, ``default``, ``gather``, ``scatter``, ``postValidate``, ``content``, ``types``, ``interfaces``, ``functions``). At the end of the node objects build process, this dict is processed to generate the required Fortran code, which is appended to ``build['content']``. The following subsections describe how to add information to it.

Component Classes and Implementations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A ``dict`` of structures defining all component classes, keyed by class name, is provided as ``build['componentClasses']``. Each component class structure has the form:

.. code-block:: none

   {
       'name':    <name of the class>,
       'members': <dict of structures defining all member implementations of the class>,
   }

Each member implementation structure has the form:

.. code-block:: none

   {
       'name':       <name of the implementation>,
       'properties': <dict of structures defining all properties of this implementation>,
   }

.. _manual-sec-buildHierarchyTypes:

Types
^^^^^

Definitions of derived types are accumulated in the ``dict`` ``build['types']``, with the key of each entry being the derived type's name. Each derived type structure has the form:

.. code-block:: none

   {
       'name':           <name of the derived type>,
       'comment':        <a description of the type>,
       'isPublic':       <True if the class should have public visibility, False otherwise>,
       'dataContent':    <list of variable definitions containing all data for this class>,
       'boundFunctions': [
           {
               'type':        <'procedure'|'generic'>,
               'descriptor':  <a function descriptor dict> [optional],
               'name':        <name of the bound method>,
               'function':    <name of function to bind to> [optional; not required if descriptor is provided],
               'description': <LaTeX-syntax description of the method> [optional; not required if descriptor is provided],
               'returnType':  <LaTeX-syntax return type of the method> [optional; not required if descriptor is provided],
               'arguments':   <LaTeX-syntax definition of all arguments to the method> [optional; not required if descriptor is provided],
           },
       ],
   }

The preferred approach is to provide a function descriptor (see Section :galacticus-ref:`buildHierarchyFunctions`), and to omit the ``function``, ``description``, ``returnType``, and ``arguments`` entries (which will be inferred from the function descriptor). The ``function``, ``description``, ``returnType``, and ``arguments`` entries will eventually be deprecated in favor of the ``descriptor`` entry.

.. _manual-sec-buildHierarchyInterfaces:

Interfaces
^^^^^^^^^^

Definitions of interfaces are accumulated in the ``dict`` ``build['interfaces']``, with the key of each entry being the interface's name. Each interface structure has the form:

.. code-block:: none

   {
       'name':      <name of the interface>,
       'comment':   <a description of the interface>,
       'intrinsic': <the intrinsic type of the function (or 'void' for a subroutine)>,
       'data':      <list of variable definitions containing all arguments for this interface>,
   }

.. _manual-sec-buildHierarchyFunctions:

Functions
^^^^^^^^^

Definitions of functions are accumulated either in the list ``build['functions']`` or are included as the ``descriptor`` in a derived type structure (this is the preferred method for functions that *are* bound to a derived type; see Section :galacticus-ref:`buildHierarchyTypes`). Each function structure has the form:

.. code-block:: none

   {
       'type':        <the type of function>,
       'name':        <function name>,
       'description': <LaTeX-syntax description of the function>,
       'modules':     <list of names of modules required by the function> [optional],
       'variables':   <list of variable definitions required by the function> [optional],
       'content':     <the code of the function (excluding opener, closer, and variable definitions)>,
   }

Module-scope Variables
^^^^^^^^^^^^^^^^^^^^^^

Any module-scope variables can be appended to the list ``build['variables']`` (e.g.\ ``build['variables'].append({...})``), using the usual definition format described in Section :galacticus-ref:`nodeBuilderVariableDefinitions`.

.. _manual-sec-sourceTreePreprocessor:

Galacticus Preprocessor Directives
----------------------------------

Galacticus has its own preprocessor for Fortran source files. This preprocesses parses each source file into an internal tree representation, performs various manipulations on that tree, and then outputs the preprocessed file for compilation. The preprocessor is used to automate and standardize many common tasks, through the inclusion of directives into the source code. Directives are written in XML, enclosed in a comment block opened by ``!![`` and closed by ``!!]``. The remainder of this section describes the various preprocessor functionalities, and gives examples of their usage.

Source Code Introspection
~~~~~~~~~~~~~~~~~~~~~~~~~

The source code introspection functionality allows automated generation of information about the source code. Specifically:

* The directive ``{introspection:location}`` in source code will be replaced with a character string giving a backtrace of the current location in the code, including any function, module, and file (including line number).

Function Attributes
~~~~~~~~~~~~~~~~~~~

Galacticus allows the specification of attributes for functions which alter the way the compiler treats them. Function attributes are specified as:

.. code-block:: none

   !$GLC function attributes {attributes} :: {functionNames}

where ``{attributes}`` is a space-separated list of attributes, and ``{functionNames}`` is a space-separated list of functions to apply these functions to. Function attribute directives may appear anywhere in a file containing the named function, but it is good practice to locate them immediately before the function.

Currently, the supported attributes are:

``unused``
   The function is marked as being *possibly* unused. Compiler warnings about unused functions will be suppressed for this function.

Source Digest
~~~~~~~~~~~~~

The ``sourceDigest`` directive will generate an :term:`MD5 hash` hash of the source code of the file in which the directive is placed, along with the source code of any files upon which it depends. This can be useful in generating unique labels (e.g. to use as suffixes in file names) which automatically update if the source code is modified. To generate a source digest simply use:

.. code-block:: none

     !![
     <sourceDigest name="mySourceDigest"/>
     !!]

A source digest will be generated and stored as a ``character(len=22)`` variable called ``mySourceDigest``.

Object Builder
~~~~~~~~~~~~~~

When constructing instances of a class from a provided parameter set, a common pattern is to need to construct other objects based on those parameters, which will be used by the instance. For example, a transfer function class might require a cosmological parameters object for its operation. In such cases, we often want to use the default instance of the required class unless a different instance is explicitly specified. The ``objectBuilder`` directive automates this process.

As an example, the following constructor requires an instance of the ``cosmologyParameters`` class, which is passes to an internal constructor:

.. code-block:: none

     function myConstructorParameters(parameters)
       use Input_Parameters2
       implicit none
       type(myClass                  )                :: myConstructorParameters
       type(inputParameters          ), intent(in   ) :: parameters
       class(cosmologyParametersClass), pointer       :: cosmologyParameters_

       !![
       <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
       !!]
       myConstructorParameters=myConstructorInternal(cosmologyParameters_)
       return
     end function myConstructorParameters

The ``objectBuilder`` directive will assign a member of the class specified by the ``class`` attribute to the variable specified by the ``name`` attribute. If the parameter set specified by the ``parameters`` attribute contains an explicit definition of the relevant class, that definition will be used to construct the instance. Otherwise, the parent parameter set will be checked for a definition of the relevant class, and so on. If no definition is found when the root parameter set is found the default instance will be used. Note that objects created by an ``objectBuilder`` directive are directly associated with the element in the input parameters XML document from which they were created. Therefore, if a later ``objectBuilder`` requires the object from that same XML element, it will reuse the one previously created.

The ``objectBuilder`` directive by default searches for a parameter named ``{class}`` where ``{class}`` is the value of the ``class`` attribute in the directive. An alternative name may be specified via the addition of a ``parameterName`` attribute.

In cases where an explicit ``parameterName`` attribute is given, it is possible to specify an explicit default for the object if no such named parameter is found. (Where no explicit ``parameterName`` attribute is given the global default of the class is used.) A default is specified by adding a ``default`` element to the directive, which should contain default specification for the object (and any subobjects) in the usual format. For example:

.. code-block:: none

    !![
    <objectBuilder class="massDistribution" parameterName="diskMassDistribution" name="diskMassDistribution" source="globalParameters">
     <default>
      <diskMassDistribution value="exponentialDisk">
       <dimensionless value="true"/>
      </diskMassDistribution>
     </default>
    </objectBuilder>
    !!]

When a class accepts a list of objects of the same type (e.g.\ to implement a summation over multiple instances), the ``copy`` attribute may be used to build multiple copies in a loop. The value of ``copy`` is a loop variable (optionally with explicit bounds as a Fortran ``do`` statement). For example:

.. code-block:: none

    !![
    <objectBuilder class="mergerTreeEvolveTimestep" name="mergerTreeEvolveTimestep_%mergerTreeEvolveTimestep_" source="parameters" copy="i"/>
    !!]

or with explicit bounds:

.. code-block:: none

    !![
    <objectBuilder class="stellarPopulationSpectraPostprocessor" name="postprocessors(i)%stellarPopulationSpectraPostprocessor_" source="parameters" copy="i=1,countPostprocessors"/>
    !!]

In the first case, the loop index ``i`` is used as the ``copyInstance`` argument when retrieving the object, allowing the parameter node to hold multiple instances. In the second case, the loop runs from 1 to ``countPostprocessors`` explicitly.

Where the object built is used without some optional argument of one of its methods---because no such value exists where the method is called---list those arguments in a ``withholds`` attribute, as space- or comma-separated ``method:argument`` pairs. For example, a task which integrates over the halo mass function, and so has no node to pass to it, declares:

.. code-block:: none

    !![
    <objectBuilder class="haloMassFunction" name="haloMassFunction_" source="parameters" withholds="differential:node"/>
    !!]

An implementation which requires one of those arguments is then rejected as soon as it is built, rather than when the method is first called, and ``scripts/build/parameterValidate.py`` rejects the combination before the model is run. See :ref:`manual-sec-capabilities`.

Object Destructor
~~~~~~~~~~~~~~~~~

This directive can (and should) be used to destroy objects built by the ``objectBuilder`` directive. The ``objectDestructor`` directive automates the process of deciding if these objects should be destroyed (or merely have pointers to them nullified). As an example, the following destructor destroys two associated objects:

.. code-block:: none

     subroutine simpleDestructor(self)
       implicit none
       type(powerSpectrumPrimordialTransferredSimple), intent(inout) :: self

       !![
       <objectDestructor name="self%transferFunction_"       />
       <objectDestructor name="self%powerSpectrumPrimordial_"/>
       !!]
      return
     end subroutine simpleDestructor

.. _manual-sec-referenceCounting:

Reference Counting
~~~~~~~~~~~~~~~~~~

Every ``functionClass`` object carries an internal reference counter which tracks how many references to the object are held. The ``objectBuilder`` directive increments this counter automatically when it retrieves or builds an object, and the ``objectDestructor`` directive decrements it, deallocating the object only when the count reaches zero. When objects are constructed directly (i.e. not via ``objectBuilder``), or when additional references to an existing object are taken, the reference count must still be kept accurate so that ``objectDestructor`` behaves correctly. Three directives automate this.

The ``referenceConstruct`` directive constructs an object via an explicit constructor, increments its reference count, and calls its ``autoHook`` method (see Section :galacticus-ref:`autoHook`). For example:

.. code-block:: none

    class(kinematicsDistributionClass), pointer :: kinematicDistribution_

    allocate(kinematicDistribution_)
    !![
    <referenceConstruct object="kinematicDistribution_" constructor="kinematicsDistributionLocal(alpha=1.0d0/sqrt(2.0d0))"/>
    !!]

which expands to an assignment of the constructor result to the object, followed by calls to ``referenceCountIncrement`` and ``autoHook`` on that object. The directive accepts the following attributes:

``object``
   The name of the variable to which the constructed object is assigned.

``constructor``
   The constructor expression to use. For long constructor expressions this may instead be given as a ``constructor`` element contained within the directive.

``owner``
   *(optional)* The name of an object owning ``object``---the assignment target is then ``{owner}%{object}``.

``nameAssociated``
   *(optional)* An alternative name by which the object is accessible at the point of the directive (e.g.\ inside an ``associate`` block). If given, this name is used in the generated code in place of ``{owner}%{object}``.

``isResult``
   *(optional)* If set to ``yes``, annotates that the reference being created is the result of the enclosing function, so ownership of the reference passes to the caller. This attribute does not change the generated code---it exists to allow static analysis of reference counting.

The ``referenceAcquire`` directive takes a new reference to an *existing* object, pointer-associating a target with a source and incrementing the reference count:

.. code-block:: none

    !![
    <referenceAcquire target="kinematicsDistribution_" source="self%kinematicsDistribution_"/>
    !!]

The ``target`` and ``source`` attributes are required; ``owner`` and ``isResult`` attributes are also accepted with the same meanings as for ``referenceConstruct`` (with ``owner`` applying to the target).

Finally, the ``referenceCountIncrement`` directive simply increments the reference count of an existing object, for cases where a new reference has been created by other means (e.g. an explicit pointer assignment):

.. code-block:: none

    !![
    <referenceCountIncrement owner="filter_" object="filter_"/>
    !!]

It accepts ``object`` (required), plus optional ``owner`` and ``isResult`` attributes as above.

Every reference created via these directives should be balanced by a matching ``objectDestructor`` directive when the reference is released.

Constructor Assignments
~~~~~~~~~~~~~~~~~~~~~~~

A common requirement in object constructors is to assign the values of arguments to the constructor to corresponding entries in the object. The ``constructorAssign`` directive performs this assignment for a list of comma-separated variables. For example:

.. code-block:: none

    function stellarMassConstructorInternal(massThreshold)
       implicit none
       type            (galacticFilterStellarMass)                :: stellarMassConstructorInternal
       double precision                           , intent(in   ) :: massThreshold
       !![
       <constructorAssign variables="massThreshold"/>
       !!]
       return
     end function stellarMassConstructorInternal

will cause the value of the ``massThreshold`` argument to ``stellarMassConstructorInternal%massThreshold``. If an argument name is prefixed with ``*`` in the variables list, pointer assignment is used instead of standard assignment.

.. _manual-sec-componentPropertyAssert:

Component Property Assertions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Many classes work only if the active node component implementations provide certain properties with certain attributes---for example, a dark matter profile that needs a gettable ``scale`` property of the ``darkMatterProfile`` component. Since which implementations are active is chosen at run time from the parameter file, such requirements must be asserted at run time, and the resulting error message should tell the user which implementations *would* satisfy the requirement. The ``componentPropertyAssert`` directive generates that assertion:

.. code-block:: none

     !![
     <componentPropertyAssert class="spheroid" properties="massStellar massGas halfMassRadius angularMomentum" require="gettable"/>
     !!]

This expands to a test that every listed property is gettable, and, if not, a call to ``Error_Report`` whose message is appended with a ``Component_List`` naming the implementations of the ``spheroid`` class that do provide all of those properties as gettable. The ``use`` statements required by the generated code are added automatically. The attributes are:

``class``
   The name of the component class, e.g. ``spheroid``. This is used both to build the name of the default component object (``defaultSpheroidComponent``) and as the class name reported in the error message---writing it once removes the risk of the two disagreeing.

``properties``
   A whitespace- and/or comma-separated list of property names of that class.

``require``
   A whitespace- and/or comma-separated list of the required attributes; any of ``gettable``, ``settable``, and ``evolvable``. Every requirement is applied to every listed property.

``message``
   Optional. Replaces the generated diagnostic. Use this where the requirement needs context that cannot be inferred from the class and property names---the location of the assertion is reported automatically, so there is no need to name the enclosing class or function.

Occasionally the test must be made in one place and reported in another---typically when the test is made once in a constructor and cached, but the error is raised later at the point of use, inside a ``select type`` over component implementations. The ``assignTo`` and ``condition`` attributes split the directive across those two places:

.. code-block:: none

     ! In the constructor:
     !![
     <componentPropertyAssert class="disk" properties="radius velocity" require="gettable" assignTo="self%diskSupported"/>
     !!]

     ! At the point of use:
     !![
     <componentPropertyAssert class="disk" properties="radius velocity" require="gettable" condition="self%diskSupported"/>
     !!]

``assignTo`` generates only the test, assigning its result to the named ``logical`` variable (which must be declared as usual). ``condition`` generates only the error report, guarded by the supplied expression. The two attributes are mutually exclusive.

Note that property names are not validated by the preprocessor: a misspelled property generates a reference to a non-existent ``%<property>IsGettable()`` binding, which the compiler rejects.

.. _manual-sec-metaProperties:

Meta-Properties
~~~~~~~~~~~~~~~

Node components define their properties statically via ``component`` directives. Sometimes, however, a class needs to attach additional per-node data without defining a new component---for example, a ``nodeOperator`` recording some quantity that a ``galacticFilter`` will later read. Such data can be attached as a *meta-property* of an existing component class, registered at runtime using the ``addMetaProperty`` directive:

.. code-block:: none

    !![
    <addMetaProperty component="basic" name="nodeFormationTime" id="self%nodeFormationTimeID" isEvolvable="no" isCreator="no"/>
    !!]

This expands to a call which registers a meta-property named ``nodeFormationTime`` in the ``basic`` component class, and stores the resulting integer identifier in ``self%nodeFormationTimeID``. That identifier is then used to access the meta-property via the component's type-bound accessors, e.g.:

.. code-block:: none

    time=basic%floatRank0MetaPropertyGet(self%nodeFormationTimeID     )
    call basic%floatRank0MetaPropertySet(self%nodeFormationTimeID,time)

(with the accessor names following the pattern ``{type}Rank{rank}MetaPropertyGet``/``Set``). Registering the same name from multiple classes yields the same identifier, so meta-properties can be shared between classes. The directive accepts the following attributes:

``component``
   The name of the component class to which the meta-property is attached (e.g. ``basic``).

``name``
   The name of the meta-property. This may also be a Fortran ``character`` variable or expression, allowing names to be constructed at runtime (e.g. one meta-property per element of a list).

``id``
   The integer variable in which to store the identifier of the registered meta-property.

``type``
   *(optional)* The type of the meta-property: ``float`` (default), ``integer``, or ``longInteger``.

``rank``
   *(optional)* The rank of the meta-property: 0 (default) or 1.

``isEvolvable``
   *(optional)* If ``yes``, the meta-property behaves as an evolvable property of the component (i.e. it is included in ODE evolution, with the usual rate accessors). Only rank-0, ``float`` meta-properties can be evolvable. Default is ``no``.

``isCreator``
   *(optional)* Set to ``yes`` in the class which is responsible for *setting* the meta-property, and ``no`` in classes which merely read it. This allows a meaningful error message (naming the class that should have been included in the model) to be reported if the meta-property is read but was never created. Default is ``no``.

The error reporting described under ``isCreator`` is supported by the ``metaPropertyDatabase`` directive, which appears exactly once (in ``source/objects/nodes/_class.F90``) and synthesizes a database mapping each known meta-property name to the ``functionClass`` implementations that create it. It is internal build infrastructure, and never needs to be used when defining or using meta-properties.

.. _manual-sec-modelFacts:

Model Facts: Dependencies Between Objects
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An object builds and owns the objects it needs (via ``objectBuilder``), but sometimes an object gives correct results only if some *other* object, which it neither owns nor builds, is also part of the model. For example, :galacticus-class:`galacticDiskHeatingImpulsive` reads the ``tidalHeatingNormalized`` property of satellites, which is evolved only if a :galacticus-class:`nodeOperatorSatelliteTidalHeating` node operator is present. Without it the property stays zero, and disks are silently never heated. Such dependencies are declared with the ``modelFact`` and ``modelRequire`` directives, conflicts between objects with the ``modelExclusive`` directive, and configurations which must agree with the ``modelConsistent`` directive. The class which establishes something declares a *fact*, named by a colon-separated token:

.. code-block:: none

    !![
    <modelFact name="satellite:tidalHeatingNormalized:evolved"/>
    !!]

and the class which depends on it declares a *requirement* on that fact:

.. code-block:: none

    !![
    <modelRequire name="satellite:tidalHeatingNormalized:evolved" reason="heating of disks requires that the tidal heating of satellites is evolved"/>
    !!]

Both directives belong in the class's *parameters* constructor, and accept an optional ``source`` attribute naming the ``inputParameters`` object to use (default ``parameters``). Facts and requirements are recorded in a registry held by the root parameter document, so they are shared by every object (and every OpenMP thread) built from one parameter file, and a new model built from a new parameter file starts with an empty registry. Recording a fact or requirement more than once has no further effect.

Requirements are checked by ``inputParameters%modelFactsValidate()``, called at points where every object that might establish a fact has been built. :galacticus-class:`taskEvolveForests` checks at the end of its parameters constructor (so the check runs under ``--dry-run``), and again after node components have been initialized (so objects owned by components are included). The check therefore does not depend on the order in which objects are built, and costs nothing once it has been made. An unmet requirement is reported as an error giving the ``reason``, the class and implementation which would establish the fact, and the XML which selects it. That help text is generated at build time from every ``modelFact`` directive in the source, and a ``modelRequire`` naming a fact which no ``modelFact`` provides fails the build, so a misspelled token cannot go unnoticed.

Some physics must be handled by only one object, or the model would double count it. For example, the tidal heating of spheroids can be applied either by the :galacticus-class:`nodeOperatorTidalHeatingSpheroids` node operator, or, along with the dark matter of the host halo, by the spheroid component's :galacticus-class:`galacticComponentHeatingClass`, but not by both. Each object which does such physics claims it exclusively, with a description of itself:

.. code-block:: none

    !![
    <modelExclusive name="spheroid:tidalHeating" description="tidal heating of spheroids by the `tidalHeatingSpheroids` node operator"/>
    !!]

An object should make the claim only if it will actually do the physics; for example, the spheroid component makes its claim only if its :galacticus-class:`galacticComponentHeatingClass` is active. Claims are checked by ``inputParameters%modelFactsValidate()`` along with requirements. Claims on the same token from more than one place in the source are reported as an error listing the description of each claimant, while repeated claims from the same place (e.g. once per OpenMP thread) are not. A token which only one ``modelExclusive`` directive in the whole source claims could never conflict, and so fails the build, as it is most likely a misspelling.

Some objects must agree on the configuration of another object which each builds for itself. For example, the standard disk component truncates its mass distribution using a :galacticus-class:`galacticComponentTruncationClass` object, while :galacticus-class:`nodeOperatorTidalMassLossDisks` uses its own such object to compute the angular momentum carried away by stripped material. If the two differ, the angular momentum of the disk becomes inconsistent with its mass distribution. Each such object declares the configuration it uses:

.. code-block:: none

    !![
    <modelConsistent name="disk:galacticComponentTruncation" object="galacticComponentTruncation_" description="the `galacticComponentTruncation` of the `tidalMassLossDisks` node operator"/>
    !!]

where ``object`` names an object whose descriptor (serialized to a string) is the value compared. Alternatively, ``value`` gives a Fortran character expression to compare instead. Values are checked by ``inputParameters%modelFactsValidate()`` along with requirements, and differing values declared for one token are reported as an error listing the description and value of each declaration, and suggesting that the object be specified once, at the top level of the parameter file (which is how objects are made the same). As for ``modelExclusive``, a token which only one ``modelConsistent`` directive in the whole source declares fails the build.

Some points to note:

* Only objects built from parameters register. Code which builds objects with their internal constructors (e.g. unit tests) neither records nor checks facts, and must call ``modelFactProvide``, ``modelFactRequire``, ``modelFactExclusive``, ``modelFactConsistent`` and ``modelFactsValidate`` itself if it needs them.
* A fact means only that some object establishing it was built. An object should declare a fact only if building it really does establish it.
* Code which builds a new model from a parameter document that it reuses (as the posterior sampling likelihoods do) must call ``inputParameters%modelFactsReset()`` between models.

.. _manual-sec-stateStorable:

State Storing
~~~~~~~~~~~~~

Galacticus supports storing its internal state to file to allow :ref:`restarts <manual-sec-restarting>`. Code to store and restore the internal state of objects of a given class can be generated automatically through use of the ``stateStorable`` directive. An example is:

.. code-block:: none

    !![
    <stateStorable class="table">
     <table1DGeneric>
      <restoreTo variables="reset" state=".true."/>
      <exclude variables="staticData"/>
     </table1DGeneric>
     <table2DLinLinLin>
      <restoreTo variables="resetX, resetY" state=".true."/>
     </table2DLinLinLin>
    </stateStorable>
    !!]

This specifies that the ``table`` class (and all child classes) can and should be stored to file as part of the representation of the internal state. Code to store and restore all data associated with any object of this class (as well as restoring polymorphic objects to the correct type) will be generated. If certain variables of the class or subclass should be restored to specific values this can be specified through a ``restoreTo`` element placed within an element with the name of the class or subclass (e.g. the ``table1DGeneric`` in the above example). The ``restoreTo`` element should specify a comma-separated list of one or more variables to set in its ``variables`` attribute, and the state to which they should be restored in its ``state`` attribute. Any variables which should be excluded from state store/restore (e.g. if their values are known to be determined statically at construction) can be specified via a ``exclude`` element---a list of variables to exclude should be given as a comma-separated list in its ``variables`` attribute.

The generated code stores a member of a class according to its type:

* intrinsic-type members (including allocatable arrays, which are restored with their original bounds) and enumerations are stored directly;
* members whose type is a ``functionClass``, or is itself declared ``stateStorable``, are stored through that type's own state store and restore functions;
* ``tabulationInverse`` members are stored through that type's ``stateStore(stateFile)`` and ``stateRestore(stateFile)`` type-bound procedures;
* pointers (other than pointers to ``functionClass`` objects) are not stored, since they reference objects owned elsewhere;
* members of types which are handles to resources that exist only in the running process (locks, open files, C pointers, timers, and the like), or which are fully configured by their constructor (such as ``rootFinder``), are not stored. Nor are ``varying_string`` members: these are names, labels, and file names set by the constructor from parameters, some of which (output file names, for example) may legitimately differ between the storing and restoring runs. These types are listed in ``UNSTORED_TYPES`` in ``python/Galacticus/Build/StateStorables.py``. A class which changes such a member after construction must make sure it is consistent after a restore---for example, by excluding any flag which records that it has been changed.

Any other member cannot be stored, and so would be left at the value it has in the freshly constructed object after a restore. This silently breaks restarts whenever a member that *is* restored refers to it---for example, a restored "initialized" flag guarding a table that was not restored, or a restored memoization key for a value that was not. The build therefore emits a warning for each such member, naming the class, the member, and its type. To resolve a warning, either make the type state-storable (with a ``stateStorable`` directive), or, if the member need not be stored, list it in an ``exclude`` element as described above (adding a brief comment explaining why). When excluding a member, also exclude (or use ``restoreTo`` to reset) any member whose restored value would be inconsistent with it---such as a flag recording that it has been initialized.

In hand-written state store/restore subroutines (for example, those of node component classes, which are not generated via the ``functionClass`` machinery), the ``stateStore`` and ``stateRestore`` directives emit the necessary per-object serialization code. Each takes a ``variables`` attribute giving a space-separated list of pointers to ``functionClass`` objects. For example:

.. code-block:: none

     subroutine Node_Component_Spin_Vector_State_Store(stateFile,gslStateFile,stateOperationID)
       use, intrinsic :: ISO_C_Binding, only : c_ptr, c_size_t
       implicit none
       integer          , intent(in   ) :: stateFile
       integer(c_size_t), intent(in   ) :: stateOperationID
       type   (c_ptr   ), intent(in   ) :: gslStateFile

       !![
       <stateStore variables="darkMatterHaloScale_"/>
       !!]
       return
     end subroutine Node_Component_Spin_Vector_State_Store

For each listed variable, the ``stateStore`` directive writes the association status of the pointer to the state file and, if associated, calls the object's ``stateStore`` method. The ``stateRestore`` directive generates the matching code for restoration: it reads the stored association status and, if the object was stored, calls its ``stateRestore`` method (reporting an error if the pointer is unexpectedly not associated on restore). These directives must be used within subroutines having the standard state store/restore interface, i.e. accepting the ``stateFile``, ``gslStateFile``, and ``stateOperationID`` arguments shown above.

.. _manual-sec-eventHooks:

Event Hooks
~~~~~~~~~~~

Galacticus provides an event hook infrastructure which allows ``functionClass`` objects to hook into events triggered elsewhere in the code. There are two components to the event hook system: the definition of an event hook point in the code, and the attachment of functions to that event hook from within a ``functionClass`` implementation.

Defining an Event Hook Point
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

An event hook point is defined using the ``eventHook`` directive. This directive is placed at the location in the code where the event should be triggered, and specifies the interface (i.e.\ the arguments) that any hooked functions must implement. For example:

.. code-block:: none

    !![
    <eventHook name="branchJumpPostProcess">
      <import>
        <module name="Galacticus_Nodes" symbols="treeNode"/>
      </import>
      <interface>
        type(treeNode), intent(inout), pointer :: node
      </interface>
      <callWith>node</callWith>
    </eventHook>
    !!]

The ``name`` attribute gives the name of the event hook. The ``interface`` element defines the Fortran declarations of the arguments to be passed to any hooked functions. The ``callWith`` element gives the list of actual arguments to pass when the event is triggered. The optional ``import`` element can be used to specify any types or symbols that should be imported into the abstract interface of hooked functions.

When the preprocessor encounters this directive, it generates code to call all functions that have been attached to this event hook. The event hook infrastructure (defined in ``Events_Hooks``) handles the list of attached functions and ensures each is called in the correct order (respecting any dependencies specified at attachment time), and with the correct OpenMP thread binding.

A simpler variant, ``eventHookStatic``, is available for cases where the set of hooked functions is fixed at compile time (i.e.\ the functions are known statically and do not change at runtime). In this case, the directive takes only a ``name`` attribute, and the hooked functions are identified by a matching directive of the same name, which specifies the function to call via a ``function`` attribute.

The supporting infrastructure for all event hooks---a typed event class for each ``eventHook`` directive with a declared ``interface``, together with its ``attach``, ``detach``, and ``isAttached`` methods---is synthesized by the ``eventHookManager`` directive. This directive appears exactly once, in the ``Events_Hooks`` module (``source/events/hooks.F90``), and is internal build infrastructure: developers defining or attaching to event hooks never need to use it.

.. _manual-sec-autoHook:

Attaching Functions to an Event Hook
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A ``functionClass`` implementation can attach one or more of its functions to event hooks by implementing an ``autoHook`` method. This method is automatically called whenever a new instance is created via deep copy (see Section :galacticus-ref:`functionClassAll`), and also on newly-constructed instances. The method should call the ``attach`` method on the relevant ``eventHookUnspecified`` object (or a typed variant) from the ``Events_Hooks`` module.

For example, the following ``autoHook`` implementation (from the abstract :galacticus-class:`coolingRadiusCoolingTime` class, and so inherited by each of its concrete classes) attaches the ``coolingTimeCalculationReset`` function to the ``calculationResetEvent`` event hook:

.. code-block:: none

     subroutine coolingTimeAutoHook(self)
       use :: Events_Hooks, only : calculationResetEvent, openMPThreadBindingAllLevels
       implicit none
       class(coolingRadiusCoolingTime), intent(inout) :: self

       call calculationResetEvent%attach(self,coolingTimeCalculationReset, &
            & openMPThreadBindingAllLevels,label='coolingRadiusCoolingTime')
       return
     end subroutine coolingTimeAutoHook

The ``attach`` method takes the following arguments:

``object_``
   The object to be passed as the first argument to the hooked function (typically ``self``).

``function_``
   The function to attach to the event hook.

``openMPThreadBinding``
   *(optional)* Specifies how the hooked function is bound to OpenMP threads. Possible values are ``openMPThreadBindingNone`` (default; the function is always called regardless of which thread triggers the event), ``openMPThreadBindingAtLevel`` (the function is only called if the current OpenMP level and thread number match), and ``openMPThreadBindingAllLevels`` (the function is called if the thread number matches at all OpenMP levels at or above the level at which the function was hooked).

``label``
   *(optional)* A label used for diagnostics and dependency resolution.

``dependencies``
   *(optional)* An array of ``dependency`` objects (of type ``dependencyExact`` or ``dependencyRegEx``) specifying ordering constraints relative to other hooks with matching labels.

Each ``functionClass`` implementation that provides (or, as here, inherits) an ``autoHook`` method must also detach its functions from event hooks in its destructor, using the ``detach`` method:

.. code-block:: none

     subroutine betaProfileDestructor(self)
       use :: Events_Hooks, only : calculationResetEvent
       implicit none
       type(coolingRadiusBetaProfile), intent(inout) :: self

       if (calculationResetEvent%isAttached(self,coolingTimeCalculationReset)) &
          & call calculationResetEvent%detach(self,coolingTimeCalculationReset)
       return
     end subroutine betaProfileDestructor

The ``isAttached`` method should always be called before ``detach`` to guard against attempting to detach a hook that was never attached. The hooked function is identified by the same function pointer used in the ``attach`` call.

.. _manual-sec-eventHooksLocking:

Thread Safety and Locking
^^^^^^^^^^^^^^^^^^^^^^^^^

Each event has both a per-thread (``threadprivate``) instance and a single, shared *global* instance (``<name>EventGlobal``). The global instance carries an ``ompReadWriteLock`` (``lock_``): ``attach`` and ``detach`` take its *write* lock while they grow or shrink the hook list, so that concurrent modifications from different threads cannot corrupt it.

The generated dispatch block at each event-trigger site loops over ``hooks_`` and calls each hooked function. It needs the number of attached hooks to bound that loop. The natural choice, the ``count()`` method, takes the *read* lock for the duration of its single-integer read of ``count_``. This is deceptively expensive: event triggers such as ``Calculations_Reset`` fire for every node before every recalculation --- millions of times per run, across all threads --- so an ``OMP_Set_Lock``/``OMP_Unset_Lock`` round-trip on each one is a measurable cost (it was found to account for roughly :math:`6\%` of the wall-clock time of a dark-matter-only model). The cost is incurred even when *no* hooks are attached to the global event (the common case: hooks attached with ``openMPThreadBindingAllLevels`` live on the ``threadprivate`` instance, not the global one), because the guard still locks, reads zero, and unlocks.

Crucially, that lock buys nothing on this path. It serializes only the read of the single ``count_`` integer; the dispatch loop that follows iterates ``hooks_`` *without* holding the lock. So a concurrent ``attach``/``detach`` --- which reallocates ``hooks_`` via ``move_alloc`` --- could already race with an in-progress dispatch loop regardless of whether ``count()`` was locked. The locked ``count()`` therefore provides neither a consistent view of the hook set nor any protection of the traversal; it only adds lock overhead.

For this reason the dispatch block uses ``countLockless()`` instead, which reads ``count_`` *without* taking the lock. This is sound because the set of hooks is established during (single-threaded) initialization and is *static* during the parallel evolution phase, so there is no concurrent writer on the hot path. The lockless read introduces no race that the unlocked traversal did not already have: it is semantically equivalent to the locked ``count()`` on this path, minus the lock. To keep the access well defined under the OpenMP memory model rather than relying on the (aligned, naturally atomic) integer load incidentally, ``countLockless()`` reads ``count_`` via ``!$omp atomic read``, and ``attach``/``detach`` correspondingly update ``count_`` via ``!$omp atomic update``.

Code that genuinely requires a serialized, consistent snapshot of the hook count (for example, logic internal to ``attach``/``detach`` themselves) should continue to use the locked ``count()``; ``countLockless()`` is intended only for hot, read-only dispatch paths that satisfy the static-hooks invariant described above.

.. _manual-sec-conditionalCall:

Conditional Call
~~~~~~~~~~~~~~~~

In some instances it is useful to be able to call a function with different combinations of optional arguments depending on certain conditions. (For example, if some combinations of optional arguments are mutually exclusive.) This can be achieved using the ``conditionalCall`` directive. An example is:

.. code-block:: none

     !![
     <conditionalCall>
      <call>self=massDistributionBetaProfile(beta{conditions})</call>
      <argument name="densityNormalization" value="densityNormalization" parameterPresent="parameters"/>
      <argument name="mass"                 value="mass"                 parameterPresent="parameters"/>
      <argument name="radiusOuter"          value="radiusOuter"          parameterPresent="parameters"/>
      <argument name="radiusCore"           value="radiusCore"           parameterPresent="parameters"/>
      <argument name="dimensionless"        value="dimensionless"        parameterPresent="parameters"/>
     </conditionalCall>
     <inputParametersValidate source="parameters"/>
     !!]

The ``call`` element specifies the function call, and contains the special sequence ``{conditions}`` which will be replaced with the conditionally-present arguments. One or more ``argument`` elements should specify the various arguments which should be included in the call. For each such element the ``name`` attribute specifies the name of the dummy argument in the called function, the ``value`` attribute specifies the value (or variables) to pass this this dummy argument. A condition for inclusion of the argument must also be specified. In the above, the special ``parameterPresent`` condition is used. The argument will be included in the call if a parameter with a name matching the ``name`` attribute exists in the parameter set named in the ``parameterPresent`` attribute. Alternatively a ``condition`` attribute can be given. An argument is included in the call if the expression given in the ``condition`` attribute evaluates to true.

Code will be generated to call the function with all possible combinations of arguments.

Optional Arguments
~~~~~~~~~~~~~~~~~~

Fortran supports optional arguments to functions, but does not provide for a default value if those arguments are not present. The ``optionalArgument`` directive allows a default value to be specified. In the following example, a default value is defined for the ``units`` argument:

.. code-block:: none

     double precision function simpleHubbleConstant(self,units)
       implicit none
       class  (cosmologyParametersSimple), intent(inout)           :: self
       integer                           , intent(in   ), optional :: units
       !![
       <optionalArgument name="units" defaultsTo="hubbleUnitsStandard" />
       !!]

       select case (units_)
       case (hubbleUnitsStandard)
          ! Return the value using the default units.
       case ....
          ! Return the value using some other units.
       end select
       return
     end function simpleHubbleConstant

The ``optionalArgument`` directive should appear after variable declarations and before any attempt to use the optional argument, and should have two attributes, ``name`` and ``defaultsTo`` which give the name of the argument variable and its default value respectively. The preprocessor will add a new variable with the same name plus an underscore suffix, and will ensure that it is initialized to the default value if the optional variable is not present, otherwise setting it to the value of the optional variable.

Note that for optional arguments that are ``intent(out)`` or ``intent(inout)`` the preprocessor currently *does not* ensure that the value of the new variable is copied back to the argument prior to exit from the function.

Enumerations
~~~~~~~~~~~~

The ``enumeration`` directive allows specification of an enumeration (a set of labels), and (optionally) functions to decode such a label from user input. The following example illustrates this usage:

.. code-block:: none

   module Cosmology_Parameters

     !![
     <enumeration>
      <name>hubbleUnits</name>
      <description>Specifies the units for the Hubble constant.</description>
      <visibility>public</visibility>
      <validator>yes</validator>
      <encodeFunction>yes</encodeFunction>
      <entry label="standard" />
      <entry label="time"     />
      <entry label="littleH"  />
     </enumeration>
     !!]

   contains

   subroutine Test_Enumeration()
       use ISO_Varying_String
       implicit none
       class(cosmologyParametersClass), pointer :: cosmologyParameters_
       cosmologyParameters_ => cosmologyParameters()
       write (0,*) "Enumeration contains ",hubbleUnitsCount," entries from ",hubbleUnitsMin," to ",hubbleUnitsMax
       write (0,*) "Hubble constant in little-h units is: ",cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)
       if (enumerationHubbleUnitsEncode('hubbleUnitsStandard') == hubbleUnitsStandard) then
         write (0,*) "Enumeration decoding succeeded"
       else
         write (0,*) "Enumeration decoding failed"
       end if
       if (enumerationHubbleUnitsEncode('standard',includesPrefix=.false.) == hubbleUnitsStandard) then
         write (0,*) "Enumeration decoding succeeded"
       else
         write (0,*) "Enumeration decoding failed"
         end if
         write (0,*) "Name from time value is '",char(enumerationHubbleUnitsDecode(hubbleUnitsTime,includePrefix=.true.)),"'"
       return
     end subroutine Test_Enumeration

   end module Cosmology_Parameters

Enumerations must be defined in the declaration section of a ``module``. The encoding and decoding functions will only be generated if the ``encode`` element is present and has content ``yes``. The enumeration variables are given ``public`` visibility by default---this can be overridden using the ``visibility`` element. If the ``validator`` element is present and set to ``yes`` then a function is created which will return true if the given value is a valid one for the enumeration. Additionally, if the ``validator`` element is present and set to ``yes`` variables are created giving a count of the number of entries in the enumeration, along with the minimum and maximum values in the enumeration. Note that the ``description`` element is used to generate an entry for the enumeration in the document, and so should be written in LaTeX\ syntax.

Input Parameters
~~~~~~~~~~~~~~~~

The ``inputParameter`` directive reads an input parameter and assigns the appropriate value to the given variable. ``inputParameter`` directives must occur within the main body of a function, subroutine, or program. A default value can be specified if desired. The following example illustrates this usage:

.. code-block:: none

     subroutine simpleParametersRead()
       implicit none
       double precision :: hubbleConstant
       !![
       <inputParameter>
         <name>HubbleConstant</name>
         <source>myParameters</source>
         <variable>hubbleConstant</variable>
         <defaultValue>69.7d0</defaultValue>
         <defaultSource>(:cite:author:`hinshaw_nine-year_2012` :cite:year:`hinshaw_nine-year_2012`; CMB\ :math:`+H_0+`\ BAO)</defaultSource>
         <description>The present day value of the Hubble parameter in units of km/s/Mpc.</description>
         <type>real</type>
         <cardinality>0..1</cardinality>
       </inputParameter>
       !!]
       if (hubbleConstant < 0.0d0) write (0,*) "The universe is collapsing!"
       return
     end subroutine simpleParametersRead

In this case, the value of the ``HubbleConstant`` parameter is assigned to the ``hubbleConstant`` variable, with a default of :math:`69.7` if no value was specified in the input parameter file. If the ``source`` element is present, the parameter will be read from the named ``inputParameters`` set, otherwise the parameter will be read from the top-level of the parameters file. The ``defaultSource``, ``description``, ``type``, and ``cardinality`` elements are used only for adding an entry for the input parameter to the documentation (``defaultSource`` and ``description`` are written in reStructuredText). The ``type`` and ``cardinality`` elements are optional. If they are absent, the type is inferred from the default value or from the declaration of the variable, and the cardinality from the shape of the variable (scalar, fixed-size array, or other array) and from whether the parameter may be omitted: it may be omitted if it has a default value, or if the parameter is read only when ``isPresent()`` reports that it is present. (A test of the form ``if (.not.parameters%isPresent('name')) call Error_Report(...)`` does not count, as it shows that the parameter is required.) Give ``type`` or ``cardinality`` explicitly only when the inferred value would be wrong---for example, for a parameter which may be omitted but is read under some other condition. A cardinality is written as one of ``1``, ``0..1``, ``N``, ``0,N`` (zero or exactly :math:`N`), ``1..*``, or ``0..*``, where a lower bound of 0 means that the parameter may be omitted.

A numeric parameter can declare bounds on its value with ``minimum`` and ``maximum`` elements, for example ``<minimum inclusive="false">0.0</minimum>``. A bound is inclusive (the parameter may equal it) unless ``inclusive="false"`` is given, and must be a number. Bounds are enforced in two places. The parameter file validator (``scripts/build/parameterValidate.py``) reports any literal value in a parameter file which violates a bound. The executable checks the value actually read---after evaluation of any expression, and including the default value---and reports a fatal error naming the parameter, its value, and the bound. Bounds can be declared only for scalar ``integer``, ``integer(kind_int8)``, and ``double precision`` parameters. A condition relating two or more parameters (for example, that one mass is less than another) cannot be expressed as a bound, and must be checked in the constructor.

It is also possible to specify a set of parameter which iterate over names defined by other directives. The following example would read one parameter named "``fileNameForXXXXXXIMF``" where "``XXXXXX``" equals the ``name`` element each ``imfRegisterName`` directive:

.. code-block:: none

     !![
       <inputParameter>
         <iterator>fileNameFor(#imfRegisterName->name)IMF</iterator>
         <source>parameters</source>
         <variable>fileNames(IMF_Index("$1"))</variable>
         <defaultValue>Galacticus_Input_Path()//"data/SSP_Spectra_imf$1.hdf5"</defaultValue>
         <description>The name of the file of stellar populations to use for the named :term:`IMF`.</description>
         <type>string</type>
         <cardinality>0..1</cardinality>
     </inputParameter>
     !!]

Input Parameter Lists
~~~~~~~~~~~~~~~~~~~~~

The ``inputParameterList`` directive will construct a ``varying_string`` array containing the names of all input parameters which are defined in the unit in which the directive appears. The name of the array is specified by the ``label`` attribute of the ``inputParameterList`` directive. If a ``source`` attribute is specified in the directive then only parameters being read from the named variable will be included in the list, otherwise any parameters read will be included. Such a list can be used to validate the names of parameters passed to a function for example.

.. _manual-sec-inputParametersValidate:

Input Parameter Validation
~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``inputParametersValidate`` directive checks that every parameter supplied to an object under construction is recognized, catching mis-spelled or misplaced parameter names in input files. It should be placed in the parameter-based constructor of every ``functionClass`` implementation, *after* all ``inputParameter`` and ``objectBuilder`` directives (so that the full set of allowed names is known). For example:

.. code-block:: none

     function stellarMassConstructorParameters(parameters) result(self)
       implicit none
       type            (galacticFilterStellarMass)                :: self
       type            (inputParameters          ), intent(inout) :: parameters
       double precision                                           :: massThreshold

       !![
       <inputParameter>
         <name>massThreshold</name>
         <source>parameters</source>
         <description>The threshold stellar mass.</description>
       </inputParameter>
       <inputParametersValidate source="parameters"/>
       !!]
       self=galacticFilterStellarMass(massThreshold)
       return
     end function stellarMassConstructorParameters

The generated code gathers the names of all parameters that the object (including any sub-objects it built) is allowed to accept, and then checks the parameter set named in the ``source`` attribute against this list, reporting an error for any unrecognized parameter. The directive accepts the following attributes:

``source``
   The name of the ``inputParameters`` object to validate.

``multiParameters``
   *(optional)* A comma-separated list of parameter names which are permitted to appear multiple times in the parameter set. This is used by classes which accept lists of objects (e.g. the ``multi`` implementations of various classes, which read multiple instances of a parameter such as ``galacticFilter``).

``extraAllowedNames``
   *(optional)* A space-separated list of additional parameter names which should be considered valid even though no ``inputParameter`` or ``objectBuilder`` directive reads them (e.g. parameters read indirectly by other means).

.. _manual-sec-parameterMigrations:

Parameter File Migrations
~~~~~~~~~~~~~~~~~~~~~~~~~

When a change to Galacticus alters the name, location, or meaning of an input parameter, a *migration* should be added so that existing parameter files continue to describe the same model. Migrations live in ``scripts/aux/migrations.xml`` and are applied by ``scripts/aux/parametersMigrate.py`` (see :galacticus-ref:`migratingParameterFiles` for how users run it).

Each migration is keyed by the **full 40-character hash of the commit that introduced the change**:

.. code-block:: xml

   <migration commit="938122648f2740d19a67598157de78201a17e4b7">
     <translation function="chandrasekhar_suppress_extended_mass"/>
   </migration>

A translation may either rewrite the parameter file declaratively, via an ``xpath`` attribute naming the elements to act on together with an action element, or dispatch to a named Python function in ``parametersMigrate.py`` (registered in that script's ``SPECIAL_FUNCTIONS`` table) when the transformation is too involved to express as an XPath rewrite. The available action elements are:

``<remove/>``
   Remove the matched parameters.

``<name new="..."/>``
   Rename the matched parameters.

``<value old="..." new="..."/>``
   Replace any value of the matched parameters equal to ``old`` with ``new``.

``<scale factor="..." description="..."/>``
   Multiply every numerical value of the matched parameters by ``factor`` (for example, when the units or the meaning of a parameter change). Values given in ``<value>`` children (as in parameter grids) and space-separated lists of values are scaled also, and Fortran-style exponents (e.g. ``5.25d-10``) are accepted. A parameter any of whose values is not a plain number (e.g. a derived parameter expression) is left entirely unchanged, with a warning, as are parameters with no value. The optional ``description`` is included in the report of each change. (Do not end the ``xpath`` with a predicate on the ``value`` attribute, such as ``name[@value]``, as that would exclude parameters whose values are given in ``<value>`` children.)

For example, the following rescales an explicitly given star formation frequency:

.. code-block:: xml

   <translation xpath="//starFormationRateSurfaceDensityDisks[@value='blitz2006']/starFormationFrequencyNormalization">
     <scale factor="0.73529411764705882" description="now per unit molecular gas mass including helium"/>
   </translation>

.. warning::

   **Commit hashes in** ``migrations.xml`` **must remain valid for the lifetime of the repository.**

   To decide which migrations to apply, ``parametersMigrate.py`` walks the git ancestry between the parameter file's recorded ``lastModified`` revision and the current ``HEAD``, and matches each commit in that ancestry against the ``commit`` attributes in ``migrations.xml`` **by exact string equality**. A hash which is not present in the history therefore matches nothing: the migration is *silently skipped*. There is no error and no warning — parameter files simply fail to migrate, and models built from them quietly change behavior.

   The practical consequences are:

   * Any operation which rewrites commit hashes (``git rebase``, ``git commit --amend``, or a squash merge) invalidates every ``migrations.xml`` entry that refers to a rewritten commit. If you rebase a branch that adds a migration, update the ``commit`` attribute to the new hash before pushing.
   * A migration must never refer to the commit that contains it, since amending that commit to insert its own hash would change the hash again. Add the migration in a *later* commit than the change it migrates.
   * For the same reason, pull requests which add migrations must be merged in a way that preserves commit hashes — see :galacticus-ref:`mergingPullRequests`.

   After rebasing such a branch, confirm the hash is still reachable (``git cat-file -e <hash>`` succeeds *and* ``git branch --contains <hash>`` lists a branch), and re-run the migration on a representative parameter file to check that the expected ``Updating to revision <hash>`` line still appears.

.. _manual-sec-functionClass:

Function Classes
~~~~~~~~~~~~~~~~

Most\ [#]_ of the internal functionality within Galacticus is provided by "function classes". These are classes (in the object oriented sense) which model some particular physical entity or concept (e.g. the underlying cosmological model) and provide one or more functions associated with that entity or concept. A default implementation of each function class can be selected at run-time, allowing for simple user-defined control of model behavior. A function class is specified by a ``functionClass`` directive, together with one or more implementations of the function class specified by their own directives.

An example of a function class directive, which defines a class for cosmological parameters (which in this case, for simplicity, consists of just the Hubble constant) is given below:

.. code-block:: none

     !![
     <functionClass>
      <name>cosmologyParameters</name>
      <descriptiveName>Cosmological Parameters</descriptiveName>
      <description>Object providing various cosmological parameters.</description>
      <default>simple</default>
      <defaultThreadPrivate>no</defaultThreadPrivate>
      <stateful>no</stateful>
      <calculationReset>no</calculationReset>
      <method name="HubbleConstant" >
       <description>Return the Hubble constant at the present day. The optional ``units`` argument specifies if the return value should be in units of km/s/Mpc (hubbleUnitsStandard), Gyr\ :math:`^{-1}` (hubbleUnitsTime), or 100 km/s/Mpc (hubbleUnitsLittleH).</description>
       <type>double precision</type>
       <pass>yes</pass>
       <argument>integer, intent(in   ), optional :: units</argument>
      </method>
     </functionClass>
     !!]

The directive should contain the following elements:

``name``
   The name of this function class.

``descriptiveName``
   A descriptive name for the function class, suitable for inclusion in the documentation.

``description``
   A description of the purpose of this function class. This description will be included into the documentation so should be written in LaTeX\ syntax.

``default``
   The default implementation to use for this function class if no choice is made in the input parameter file.

``defaultThreadPrivate``
   *(optional)* If present and set to ``yes`` then the default implementation of this function class will be made OpenMP thread private. Otherwise, the default implementation is shared between threads. A thread private default implementation can be useful if the function class may need to generate look-up tables unique to each thread on the fly for example.

``calculationReset``
   *(optional)* If present and set to ``yes`` then the default implementation of the function class is assumed to possibly want to reset its calculations when the active :term:`node` changes (see Section :galacticus-ref:`autoHook`). In this case, an additional method is generated for the function class: ``calculationReset`` with interface:

   .. code-block:: none

          subroutine calculationReset(self,thisNode)
            class  (functionClassBaseName), intent(inout)          :: self
            type   (treeNode             ), intent(inout), pointer :: thisNode
          end subroutine calculationReset

   This method has a null implementation for the base class of the function class, but can be overridden to reset calculations of any given implementation.

``method``
   Each ``method`` element defines a method which the function class will support, the name of which is given by a ``name`` attribute. The method definition must contain the following elements:

   ``description``
      A description of this method (in LaTeX\ syntax) suitable for inclusion into the documentation.

   ``type``
      The type of the function (e.g. ``double precision``; use ``void`` for a subroutine).

   ``pass``
      If ``yes`` pass the object that the method was called on as the first argument.

   ``argument``
      *(optional)* Zero or more declarations (in standard Fortran syntax) for the method arguments (there is no need to specify the declaration for the object upon which the method was called in the case where this object is passed to the method function).

Implementations of this function class must be declared with a directive having the same name as the function class (i.e. ``cosmologyParameters`` in the example above). The directive must give the name of the implementation as an attribute, and a description of the implementation suitable for inclusion into the documentation. Each implementation should be placed in a separate file---the preprocessor will find these files and merge the implementations and function class definition into a single file for compilation. Each implementation should declare a class which extends the basic function class, constructor interfaces, and any module-scope data required by the class. The implementation should also define all necessary functions required by the class (separated from the declarations by a ``contains`` keyword). An example is given below:

.. code-block:: none

     !![
     <cosmologyParameters name="cosmologyParametersSimple">
      <description>Provides the Hubble constant: :math:`H_0`.</description>
     </cosmologyParameters>
     !!]
     type, extends(cosmologyParametersClass) :: cosmologyParametersSimple
        private
        double precision :: HubbleConstantValue
      contains
        final     ::                    simpleDestructor
        procedure :: HubbleConstant  => simpleHubbleConstant
     end type cosmologyParametersSimple

     interface cosmologyParametersSimple
        module procedure simpleDefaultConstructor
        module procedure simpleConstructor
     end interface cosmologyParametersSimple

   contains

     function simpleDefaultConstructor()
       implicit none
       type(cosmologyParametersSimple) :: simpleDefaultConstructor

       ! Construct an instance of this class using a value of the Hubble constant read from the input parameter file.
       !![
       <inputParameter>
         <name>H_0</name>
         <variable>simpleDefaultConstructor%HubbleConstantValue</variable>
         <defaultValue>69.7d0</defaultValue>
         <defaultSource>(:cite:author:`hinshaw_nine-year_2012` :cite:year:`hinshaw_nine-year_2012`; CMB\ :math:`+H_0+`\ BAO)</defaultSource>
         <description>The present day value of the Hubble parameter in units of km/s/Mpc.</description>
         <type>real</type>
         <cardinality>0..1</cardinality>
       </inputParameter>
       !!]
       return
     end function simpleDefaultConstructor

     function simpleConstructor(HubbleConstant)
       implicit none
       type            (cosmologyParametersSimple)                :: simpleConstructor
       double precision                           , intent(in   ) :: HubbleConstant

       ! Construct an instance of this class using a value of the Hubble constant provided directly.
       simpleConstructor%HubbleConstantValue=HubbleConstant
       return
     end function simpleConstructor

     elemental subroutine simpleDestructor(self)
       implicit none
       type(cosmologyParametersSimple), intent(inout) :: self

       ! Do any clean-up required by this class when an instance goes out-of-scope.
       return
     end subroutine simpleDestructor

     double precision function simpleHubbleConstant(self,units)
       implicit none
       class  (cosmologyParametersSimple), intent(inout)           :: self
       integer                           , intent(in   ), optional :: units

       ! Do whatever is necessary to return the Hubble constant in the appropriate units.
       return
     end function simpleHubbleConstant

In the above example, we define a "simple" implementation of the cosmologyParameters class. Key points are:

Name:
   The name should always be prefixed with the function class name. In this case, we have a ``simple`` implementation of the ``cosmologyParameters`` function class, and so our name is ``cosmologyParametersSimple``.

   The remainder of the name, after the class prefix, is the value which selects this implementation in a parameter file---``simple`` here. Choose a readable one: it is part of the user-facing API, not merely an internal identifier.

   Occasionally a readable name cannot be used, because Fortran limits an identifier to **63 characters** and the build generates further identifiers from this name by appending suffixes (``ConstructorParameters``, a method name, a trailing underscore for the implementation's submodule, and so on). Where that limit forces an abbreviated name, give the directive an ``alias`` attribute carrying the readable form:

   .. code-block:: xml

      <virialDensityContrast name="virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt"
                             alias="sphericalCollapseCollisionlessMatterCosmologicalConstant">

   The alias is the value documented, written into descriptors, and reported by the ``objectType`` method and by the error message listing the available implementations. The abbreviated name continues to be accepted in parameter files, so adding an alias breaks nothing and needs no migration. Use an alias *only* where the length limit forces it---an abbreviation which would fit in full should simply be renamed.

Extends:
   The base class for the function class is always the function class name suffixed with ``Class``, in this case ``cosmologyParametersClass``. Implementations must always be extensions of either this base class, or of another implementation.

Procedures:
   The implementation must define procedures for all methods of the function class, *except* for where a method specified a ``code`` element in the function class directive (in which case a procedure for the method may still be optionally defined). Specification of a ``final`` function is encouraged.

Constructors:
   The implementation must specify at least one constructor, which takes no arguments (usually known as the default constructor). This constructor must create an instance of the implementation, setting any parameters from the input parameter file as necessary. Additional constructors may be defined as required.

Procedures:
   All required procedures (including constructors and destructors) should be given after a line containing the ``contains`` keyword. Galacticus coding policy is that all procedures associated with an implementation should be prefixed with the implementation name, ``simple`` in this case.

Functionality to store and restore the state (see :ref:`here <manual-sec-restarting>`) of classes built via a ``functionClass`` directive are automatically built. Which members are stored, and the build warning emitted for members which cannot be, are described :ref:`here <manual-sec-stateStorable>`. If variables of a given implementation should be restored to a specific state, this can be specified by adding a ``restoreTo`` element within a ``stateStorable`` element of the directive declaring the implementation. The ``restoreTo`` element should specify a comma-separated list of one or more variables to set in its ``variables`` attribute, and the state to which they should be restored in its ``state`` attribute. Any variables which should be excluded from state store/restore (e.g. if their values are known to be determined statically at construction) can be specified via a ``exclude`` element (also within the ``stateStorable`` element)---a list of variables to exclude should be given as a comma-separated list in its ``variables`` attribute. For example:

.. code-block:: xml

    <stellarAstrophysics name="stellarAstrophysicsFile">
     <stateStorable>
      <!-- Data read from file on demand: none of it, including the flag recording that it was read, is restored. -->
      <exclude variables="readDone, tableMassEjected"/>
     </stateStorable>
    </stellarAstrophysics>

An implementation which reads data from a file named at run time can declare that file in a ``runTimeFileDependencies`` element, giving a space-separated list of the members holding file names in its ``paths`` attribute. When its descriptor is computed with ``includeFileModificationTimes=.true.`` the name and modification time of each such file which exists are then included, so that a cache file named from the descriptor (see :ref:`here <manual-sec-growingATabulation>`) changes when the file is modified. An implementation which extends another inherits that implementation's ``runTimeFileDependencies`` element, unless it gives its own, which then replaces the inherited one. An empty ``paths`` attribute removes the inherited dependencies. This is appropriate for a file which is itself a cache, named from a hash of everything that determines its contents (as for the transfer functions computed by CAMB, CLASS and AxionCAMB, which extend ``transferFunctionFile``): such a file adds nothing to the descriptor, may not exist until the object is first used, and is rewritten whenever it is extended. For example:

.. code-block:: xml

    <transferFunction name="transferFunctionCAMB">
     <description>...</description>
     <runTimeFileDependencies paths=""/>
    </transferFunction>

.. _manual-sec-capabilities:

Capabilities
^^^^^^^^^^^^

Some implementations can only answer a method when given one of its optional arguments. A halo mass function may need a ``node``, for example, or a critical overdensity a ``mass``. Declare this with a ``requires`` element in the directive declaring the implementation, naming the method and the argument:

.. code-block:: none

    !![
    <haloMassFunction name="haloMassFunctionPressSchechter">
     <description>...</description>
     <requires method="differential" argument="node"/>
     <requires method="integrated"   argument="node"/>
    </haloMassFunction>
    !!]

The argument must be an optional argument of that method, or the build fails. A requirement is inherited by implementations which extend the declaring one. It must also be declared for any method whose default implementation calls a method that has the requirement---``integrated`` above, whose default integrates ``differential``.

An implementation which passes the arguments it is given on to another object of the same class, such as a decorator which multiplies a mass function, inherits that object's requirements. Declare this with a ``forwards`` element naming the object's component:

.. code-block:: none

    !![
    <haloMassFunction name="haloMassFunctionMultiplier">
     <description>...</description>
     <forwards object="massFunction_"/>
    </haloMassFunction>
    !!]

Omit ``forwards`` for an object which is always given the argument by the implementation itself.

``requires`` and ``forwards`` elements follow all other elements of the directive, with every ``requires`` before any ``forwards``. From them a ``requires(method,argument)`` method is generated for every class. It returns true if the object requires that argument, and it is an error to ask about a pair which is not an optional argument of one of the class' methods. Consumers declare the arguments they never supply through the ``withholds`` attribute of the ``objectBuilder`` directive, which calls this method when the object is built. A consumer which receives an object in any other way can call ``requires`` itself in its constructor. The parameter catalog records all three markers, and ``scripts/build/parameterValidate.py`` reports a ``capability`` error for any parameter file which combines an implementation with a consumer that withholds an argument it requires. The validator follows objects inherited from enclosing parameters, ``idRef`` references, forwarding implementations, class defaults and inline ``<default>`` objects, as ``objectBuilder`` does, and includes objects built by a hand-written call and declared in ``<allowedParameters>``.

.. _manual-sec-allowedParametersHeld:

Allowed Parameters of Unlimited Polymorphic Members
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A generated ``allowedParameters`` method lists the parameter names which an object accepts. Its constructor's input parameters and ``objectBuilder`` directives are added automatically, and each member object adds the names of the objects which it builds. Parameter validation uses this list, so an object built by a member may be placed alongside the object which owns that member, as well as inside it.

An implementation which holds an object as an unlimited polymorphic (``class(*)``) pointer, to avoid a circular module dependency, builds it through a global function rather than an ``objectBuilder`` directive, so the preprocessor cannot see it. Declare such an object with an ``allowedParameters`` element in the directive declaring the implementation:

.. code-block:: none

    !![
    <powerSpectrumPrimordialTransferred name="powerSpectrumPrimordialTransferredSimple">
     ...
     <allowedParameters>
      <object variable="powerSpectrumNormalizer_" name="powerSpectrumNormalizer" source="parameters" function="Power_Spectrum_Normalizer_Allowed_Parameters_" module="Functions_Global"/>
     </allowedParameters>
    </powerSpectrumPrimordialTransferred>
    !!]

The parameter ``name``, read from the ``source`` parameters, is then allowed, and ``function`` (a global function, from ``module``) is called with the member ``variable`` to add the parameters which the held object allows. The global function takes the arguments of the ``allowedParameters`` method, preceded by the ``class(*)`` object, and calls that method on it. Several objects may be held in one member (a derived type which holds a set of objects, say): declare each, with the same ``variable`` and ``function``, and the function is called once, to add the parameters allowed by all of them. The ``allowedParameters`` element follows any ``assignment`` element.

Where the implementation keeps no member which holds the object (it passes the object on to another which it builds by hand, say), omit ``variable``, ``function`` and ``module``. The name of the object is then allowed, but the parameters which the object itself allows are not added. The ``outputAnalysis`` implementations which build the objects of the ``percolation`` virial density contrast are examples:

.. code-block:: none

     <allowedParameters>
      <object name="darkMatterProfileDMO" source="parameters"/>
      ...
     </allowedParameters>

Declaring such objects also lets the parameter tools see them: ``scripts/parameters/parametersGraph.py`` reads these declarations to find what an implementation builds.

.. _manual-sec-deepCopy:

Deep Copy Infrastructure
^^^^^^^^^^^^^^^^^^^^^^^^

Deep copy functionality is generated automatically for all classes built via the ``functionClass`` directive. The generated ``deepCopy`` method copies all data members of an object into a destination object of the same type. In most cases this happens automatically, with the preprocessor detecting and appropriately handling pointer members, allocatable arrays, and nested ``functionClass`` objects. After a deep copy is made, ``autoHook`` (see Section :galacticus-ref:`autoHook`) is called on the destination object to re-establish any event hook attachments.

In some cases, the default deep copy behavior must be customized. This is done by adding a ``deepCopy`` element to the directive declaring the ``functionClass`` implementation. For example:

.. code-block:: none

    !![
    <coolingRadius name="coolingRadiusBetaProfile">
     ...
     <deepCopy>
      <functionClass variables="radiation"/>
     </deepCopy>
    </coolingRadius>
    !!]

The ``deepCopy`` element may contain the following sub-elements:

``functionClass``
   A ``functionClass`` element with a ``variables`` attribute specifying a comma-separated list of member variable names identifies member variables that are ``functionClass`` objects but are *not* declared as ``class(…), pointer`` (e.g.\ they are declared as ``type(…), pointer`` or are not pointers). The deep copy infrastructure will perform a full deep copy of these objects (recursively calling ``deepCopy`` on them) and will call ``autoHook`` on the copies.

``ignore``
   An ``ignore`` element with a ``variables`` attribute specifying a comma-separated list of variable names instructs the preprocessor to skip those variables during deep copy. This is useful for members whose values are managed externally (e.g.\ elements of a linked list that are populated separately) and should not be replicated during a deep copy.

``increment``
   An ``increment`` element with a ``variables`` attribute specifying a comma-separated list of variable names causes those variables to be incremented in the destination object after the copy. The optional ``atomic`` attribute (set to ``yes``) may be used to make the increment an OpenMP atomic operation.

In addition to the deep copy functionality generated within ``functionClass`` objects, the preprocessor provides three standalone directives for use in other contexts:

``deepCopyReset``
   Resets the internal ``copiedSelf`` pointer on one or more ``functionClass`` objects before beginning a new sequence of deep copies. Usage:

   .. code-block:: none

       !![
       <deepCopyReset variables="self%myObject_"/>
       !!]

``deepCopy``
   Performs a deep copy of a source ``functionClass`` object into a destination object. Usage:

   .. code-block:: none

       !![
       <deepCopy source="self%myObject_" destination="newObject_"/>
       !!]

   The ``autoHook`` method is called on the destination object after the copy.

``deepCopyFinalize``
   Resets the ``copiedSelf`` pointer after a sequence of deep copies is complete. Usage:

   .. code-block:: none

       !![
       <deepCopyFinalize variables="self%myObject_"/>
       !!]

These three directives are typically used in sequence when manually deep-copying a ``functionClass`` member: first ``deepCopyReset`` to prepare the source, then ``deepCopy`` to perform the copy, then ``deepCopyFinalize`` to clean up.

Deep Copy Actions
^^^^^^^^^^^^^^^^^

Some types which are *not* ``functionClass`` objects nevertheless require special actions to be performed on any copy of an object made during a deep copy---for example, resetting an "initialized" flag, or reallocating an external (e.g. GSL) resource that must not be shared between copies. The ``deepCopyActions`` directive, placed in the declaration section of the module defining such a type, declares these actions. For example, the ``rootFinder`` class uses:

.. code-block:: none

    !![
    <deepCopyActions class="rootFinder">
     <rootFinder>
      <setTo variables="functionInitialized" state=".false."/>
     </rootFinder>
    </deepCopyActions>
    !!]

The ``class`` attribute names the base class to which the actions apply. The directive then contains one element per type in the class hierarchy (named for that type), each of which may contain:

``setTo``
   Sets each member variable in the comma-separated ``variables`` attribute to the value given by the ``state`` attribute.

``methodCall``
   Calls the type-bound method named by the ``method`` attribute (with any arguments given via an ``arguments`` attribute)---used, for example, by the ``interpolator`` class to reallocate its GSL interpolator objects in the copy.

The preprocessor generates a type-bound ``deepCopyActions`` method for the class (with a ``select type`` branch for each non-abstract type descended from it, applying the actions declared at each level of the inheritance chain). The deep-copy code generated for ``functionClass`` objects automatically calls this method on any member object of such a class after it is copied.

.. _manual-sec-genericProgramming:

Generic Programming
~~~~~~~~~~~~~~~~~~~

The preprocessor supports generic programming by allowing generic types to be defined, which are automatically expanded to a set of specific types. Significant flexibility is provided to allow control over how each specific type is handled. A generic type is specific via a ``generic`` directive such as:

.. code-block:: none

     !![
     <generic identifier="Type">
      <instance label="Logical"        intrinsic="logical"                         outputConverter="regEx¦(.*)¦char($1)¦"/>
      <instance label="Integer"        intrinsic="integer"                         outputConverter="regEx¦(.*)¦$1¦"      />
      <instance label="Double"         intrinsic="double precision"                outputConverter="regEx¦(.*)¦$1¦"      />
      <instance label="LogicalRank1"   intrinsic="logical          , dimension(:)" outputConverter="regEx¦(.*)¦char($1)¦"/>
      <instance label="IntegerRank1"   intrinsic="integer          , dimension(:)" outputConverter="regEx¦(.*)¦$1¦"      />
      <instance label="DoubleRank1"    intrinsic="double precision , dimension(:)" outputConverter="regEx¦(.*)¦$1¦"      />
     </generic>
     !!]

The above defines a generic type, which will be identified using the label "``Type``". The directive contains several ``instance`` elements, each of which specifies a specific type which should be implemented for the generic type. Each instance can contain an arbitrary number of attributes which specify strings or regular expressions which will be used to construct the specific implementation.

A generic directive applies to the entire unit within which it is scoped. The preprocessor will examine every element within that unit. If a generic tag (see below) is found in the opening of any subunit, that entire subunit is copied once for each instance, and any generic tags replaced with the appropriate content from the ``instance`` element. Where a generic tag is found in a non-opening line (and that line is not contained within a subunit whose opener *does* contain a generic tag), the line itself is replicated in the same way.

An example of the usage of generic tags using the above generic directive is:

.. code-block:: none

     type :: exampleType
        private
        .
        .
        .
      contains
        final     ::        exampleTypeDestroy
        procedure ::        exampleTypeSet{Type¦label}
        generic   :: set => exampleTypeSet{Type¦label}
     end type exampleType

   contains

     subroutine exampleTypeSet{Type¦label}(self,setValue)
       implicit none
       class           (exampleType), intent(in   ) :: self
       {Type¦intrinsic}             , intent(in   ) :: setValue

       {Type¦match¦^Logical¦! Do something to set a logical value.¦! Do something different to set a numerical value.¦}
       write (0,*) "Value is: ",{Type¦outputConverter¦setValue}
     end subroutine exampleTypeSet{Type¦label}

In this example, the ``exampleType`` class is defined to have a generic ``set`` method. The presence of the ``{Type@¦@label}`` generic tag will cause those lines to be replicated with the tag replaced by the content of the ``label`` attribute of each instance of the generic type. In the contained subroutine, a generic tag appears in the opener. As such, the entire subroutine will be replicated once for each instance of the generic type, and the generic tags replaced as appropriate.

When a generic instance attribute begins with ``regEx``, matching generic tags are handled differently. In particular, a match-and-replace regular expression is applied to the third element of the generic tag (elements are separated by broken vertical bar characters). The match and replace components of the regular expression are defined in the instance attribute, once again separated by broken vertical bars.

Finally, the special generic tag ``match`` acts as a ternary operator. If the regular expression specified in the third element matches the ``label`` attribute of a specific instance, the generic tag is replaced with its fourth element, otherwise it is replaced with its fifth element.

.. _manual-sec-parameterizedDerivedTypes:

Parameterized Derived Types
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Fortran *parameterized derived types* (PDTs)---derived types carrying ``kind`` and/or ``len`` type parameters, for example ``type :: tensor(rank, dimension)`` instantiated as ``type(tensor(2, 3)) :: t``---are **not supported** in the Galacticus source code. The build parser detects both PDT definitions (``type :: name(...)``) and parameterized declarations (``type(name(...)) :: ...``) and aborts the build with an explicit error. This is a deliberate design decision, not an oversight; the reasoning and the (narrow) conditions under which it might be revisited are recorded here so the question has a durable answer.

Why PDTs are not used
^^^^^^^^^^^^^^^^^^^^^

* **The build toolchain cannot represent them.** Every source file is parsed by the in-house preprocessor (:galacticus-ref:`sourceTreePreprocessor`), whose type-definition and declaration recognizers do not understand type-parameter lists. A PDT would fail to be recognized as a type and would be *silently* dropped from the generated state-store, deep-copy, source-digest, and module-dependency code---a wrong-behavior failure rather than a compile error. Rather than leave that trap open, the parser rejects PDT syntax loudly (see issue `#114 <https://github.com/galacticusorg/galacticus/issues/114>`_).

* **The genericity Galacticus actually needs lies along axes PDTs cannot express.** The code's real generic-programming needs vary over *intrinsic type* (e.g. integer vs. double vs. ``varying_string``), *array rank*, and *attribute* (pointer vs. allocatable). PDT ``kind``/``len`` parameters express none of these---they vary only compile-time size/kind within a single intrinsic type, of which Galacticus has essentially no unaddressed duplication. Where genuine genericity is required, the generic-programming preprocessor directives (:galacticus-ref:`genericProgramming`) already provide it, and are strictly more capable than PDTs.

* **Compiler maturity and language direction.** PDTs are among the least-mature features of the supported compiler, and the Fortran standards committee's chosen direction for generic programming is the templates facility of Fortran 2028, not PDTs. Investing in PDTs would be a detour rather than a step along that path; the generic-programming directives are, in effect, a home-grown template mechanism that native templates could eventually replace.

Adding new fixed-size numeric types
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If a family of fixed-size numeric types is ever needed (for example, tensor shapes beyond the existing rank-2, dimension-3, symmetric tensor used for tidal fields), implement it with the generic-programming preprocessor directives (:galacticus-ref:`genericProgramming`), supplying any per-shape packing or contraction conventions as instance attributes---**not** as a PDT.

When to revisit
^^^^^^^^^^^^^^^

Reconsider PDT support only if *all* of the following hold: (a) a concrete need arises for a family of fixed-size numeric types differing *only* in a compile-time size or kind within a single intrinsic type; (b) the generic-programming directives are a demonstrably poor fit; (c) the supported ``gfortran`` release has carried mature, bug-quiet PDT support for several releases; and (d) the preprocessor's type-definition and declaration parsers (plus the state-store, deep-copy, and dependency generators) have been extended to represent type parameters. Even then, support should be restricted to ``kind`` parameters---``len``-parameterized PDTs should be considered permanently out of scope on performance and portability grounds.
Allocations
~~~~~~~~~~~

The ``allocate`` directive emits an ``allocate()`` statement for an array whose rank is not known when the code is written---for example, in code templated over types of different rank via the generic programming infrastructure. The rank is inferred from the variable's declaration (after any generic expansion), and the shape is drawn from a second array or a size variable. For example:

.. code-block:: none

    !![
    <allocate variable="luminosities" shape="shapeLines"/>
    !!]

expands, for a rank-2 ``luminosities``, to ``allocate(luminosities(shapeLines(1),shapeLines(2)))``. The directive accepts the following attributes:

``variable``
   The name of the allocatable variable to allocate.

``shape``
   *(optional)* The name of an array whose elements give the size of the allocated variable along each dimension.

``size``
   *(optional)* The name of an array whose extent along each dimension (i.e. ``size({array},dim=i)``) gives the size of the allocated variable along that dimension---used to allocate one array to match the shape of another.

``rank``
   *(optional)* Explicitly specifies the rank, overriding the rank inferred from the variable's declaration.

Iterating Over Array Elements
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``forEach`` directive wraps the code it contains in a set of loops over every element of a named array, for cases where the rank of the array is not known when the code is written (e.g. in code templated via the generic programming infrastructure). The ``variable`` attribute names the array, and the rank of the generated loop nest is inferred from that variable's declaration. Within the contained code, the placeholder ``{index}`` is replaced by the indexing expression for the current element (e.g. ``(foreach__1,foreach__2)``; empty for a scalar), ``{{index}}`` is replaced by the comma-separated list of index variables, and ``%index%`` is replaced by a suitable format specifier for writing those indices. This directive is used only in highly-generic infrastructure code (currently the unit testing framework)---most code knows the rank of its arrays and can use ordinary loops.

Method Descriptions
~~~~~~~~~~~~~~~~~~~

The ``methods`` directive attaches documentation to the type-bound procedures of a derived type. It is placed inside the type definition, alongside the procedure bindings it describes, and contains one ``method`` element per method, with ``method`` and ``description`` attributes giving the method's name and a description of what it does. For example, from the ``rootFinder`` class:

.. code-block:: none

     type :: rootFinder
        ...
      contains
        !![
        <methods docformat="rst">
          <method description="Set the function that evaluates :math:`f(x)` to use in a ``rootFinder`` object." method="rootFunction"/>
          <method description="Set the type of algorithm to use in a ``rootFinder`` object."                    method="type"        />
          <method description="Set the tolerance to use in a ``rootFinder`` object."                            method="tolerance"   />
        </methods>
        !!]
        procedure :: rootFunction => rootFunctionSet
        procedure :: type         => typeSet
        procedure :: tolerance    => toleranceSet
        ...
     end type rootFinder

The optional ``docformat="rst"`` attribute marks the descriptions as being written in reStructuredText (descriptions without it are treated as the older LaTeX dialect). These descriptions are extracted into this documentation, so should be provided for every type-bound procedure of a hand-written type. Note that for the *standard* methods of a ``functionClass`` implementation, descriptions are instead given via the ``description`` element of each ``method`` in the ``functionClass`` directive---explicit ``methods`` directives are needed only for methods unique to an implementation, and for types built outside of the ``functionClass`` system.

Workarounds
~~~~~~~~~~~

The ``workaround`` directive annotates code that exists only to work around a bug in a compiler or other tool. It takes no action in the build---it exists to document the workaround (a list of all current workarounds, generated from these directives, appears in this documentation), and to make workarounds easy to find and remove once the underlying bug is fixed. Wrap the workaround code in the directive:

.. code-block:: none

    !![
    <workaround type="gfortran" PR="105807" url="https://gcc.gnu.org/bugzilla/show_bug.cgi?id=105807">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    dummyPointer_      => self%vector_
    self%vectorManager =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]

The ``type`` attribute (required) names the tool containing the bug (e.g. ``gfortran``), while the optional ``PR`` and ``url`` attributes identify the relevant bug report. A ``description`` element should explain the bug being worked around. Optional ``seeAlso`` elements (with the same ``type``/``PR``/``url`` attributes) can reference related bug reports.

A workaround in the code generator (``python/``), the build scripts (``scripts/``) or the ``Makefile``---including one in the Fortran that the code generator emits---is marked instead by the opening tag of the directive, closed with ``/>``, as a comment, followed by comments explaining the bug:

.. code-block:: python

    # <workaround type="gfortran" PR="94446" url="https://gcc.gnu.org/bugzilla/show_bug.cgi?id=94446"/>
    # Using sizeof() on a treeNode object causes a bogus "type mismatch" error, so the size is reported as zero.

These are checked by ``workaroundChecker.py`` (below) like those in the Fortran source, but do not appear in the list of workarounds in this documentation. Directives in ``tests`` directories are not checked, as test fixtures contain example directives.

The ``Workarounds`` workflow (``.github/workflows/workarounds.yml``) runs ``scripts/aux/workaroundChecker.py`` daily, which looks up the ``PR`` of every ``workaround`` directive in GCC's Bugzilla and fails if any of them has been marked ``RESOLVED``---so that fixed bugs do not leave dead workarounds behind. A bug being fixed upstream does not always mean the workaround can be removed immediately though: typically we must wait until the fix appears in a released compiler that is available on all of the platforms we build for. For such cases, open an issue recording what must happen before the workaround can be removed, and reference it from the directive with the optional ``issue`` attribute:

.. code-block:: none

    <workaround type="gfortran" PR="105807" url="https://gcc.gnu.org/bugzilla/show_bug.cgi?id=105807" issue="1234">

The attribute takes either a bare issue number in this repository (as above) or a full URL. The checker then reports the workaround as *staged for removal* and does not fail, for as long as the referenced issue remains open---if the issue is closed while the workaround is still present the checker begins to fail again. Only one occurrence of a given ``PR`` need carry the attribute; a single issue tracks removal of all workarounds for that bug.

Module Scoping
~~~~~~~~~~~~~~

Each implementation of a ``functionClass`` is generated into its own submodule (see Section :galacticus-ref:`functionClass`). By default, private module-scope variables declared in an implementation's source file are moved into that submodule. The ``scoping`` directive overrides this for variables that must remain at *module* scope---for example, a ``parameter`` used in the declaration of a type component, which must be visible where the type itself is defined. It is placed in the declaration section of the file, and contains a ``module`` element whose ``variables`` attribute lists (comma-separated) the variables to keep at module scope:

.. code-block:: none

    !![
    <scoping>
     <module variables="outputRootMassesBufferSize"/>
    </scoping>
    !!]
    integer, parameter :: outputRootMassesBufferSize=1000

Internal Infrastructure Directives
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A few directives are internal build infrastructure, each appearing at exactly one point in the source. They are listed here for completeness---developers will not normally need to use them.

``parameterMigration``
   Used in the input parameter reading code (``source/utility/input_parameters.F90``). Expands to an array of the commit hashes listed in ``scripts/aux/migrations.xml``, used to decide which parameter migrations must be applied to bring an input parameter file up to date. (New migrations are added to ``migrations.xml``, not via this directive.)

``dependenciesInitialize``
   Used in the ``Dependencies`` module (``source/utility/dependencies.F90``). Expands to code populating the registry of dependency versions (from the ``aux/dependencies.yml`` manifest) so that the versions of libraries used in the build can be queried at run time.

``expiry``
   An annotation marking code that supports a deprecated feature and is scheduled for removal. The ``version`` attribute gives the Galacticus version at which the code is expected to be removed.

``interTreePositionInsert``
   A legacy annotation (in the Cartesian position component) marking the function which transfers position histories when a satellite node is moved between trees. New code should instead attach to the inter-tree event hooks (e.g. ``interTreeSatelliteInsertEvent``; see Section :galacticus-ref:`eventHooks`).

Numerical Tools
---------------

Galacticus provides a variety of tools to solve basic numerical problems. These can be found in files under ``source/numerical/``. Galacticus makes use of the `GNU Scientific Library <http://www.gnu.org/software/gsl/>`_ for many of these tools, but typically provides a higher-level wrapper around those functions, providing a cleaner interface and, in some cases, additional functionality.

Finding Roots of Equations
~~~~~~~~~~~~~~~~~~~~~~~~~~

Tools for solving equations of the form :math:`f(x)=0` are provided by the ``rootFinder`` object (available via the ``Root_Finder`` module). Typical use of this object is as follows:

.. code-block:: none

   ! Import the module.
   use Root_Finder
   ...
   ! Create a rootFinder object - make it OpenMP threadprivate so it can be used
   ! simultaneously by all threads.
   type(rootFinder), save :: finder
   !$omp threadprivate(finder)
   ...
   ! Check if our root finder has been initialized.
   if (.not.finder%isInitialized()) then
     ! Specify the function that evaluates f(x).
     call finder%rootFunction   (myRootFunction                     )
     ! Specify the type of root-finding algorithm - this is optional (Brent's
     ! method will be used by default).
     call finder%type           (GSL_Root_fSolver_Brent             )
     ! Specify the tolerances to use in finding the root. Both arguments are
     !optional - values of 1.0d-10 will be used for both absolute and relative
     ! tolerance by default.
     call finder%tolerance      (toleranceAbsolute,toleranceRelative)
     ! Specify how the initially provided range can be expanded to bracket the
     ! root. This is optional - if not provided no range expansion will be attempted.
     call finder%rangeExpand                                               &
          &  (                                                             &
          &   rangeExpandDownward          =0.5d0                        , &
          &   rangeExpandUpward            =2.0d0                        , &
          &   rangeExpandType              =rangeExpandMultiplicative    , &
          &   rangeDownwardLimit           =1.0d-3                       , &
          &   rangeUpwardLimit             =1.0d+3                       , &
          &   rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &
          &   rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative
          &  )
   end if
   x=finder%find(rootGuess=1.0d0)
   .
   .
   .
   double precision function myRootFunction(x)
     implicit none
     double precision, intent(in   ) :: x
     ...
     return
   end function myRootFunction

The above example begins by importing the ``Root_Finder`` module and then creating a ``rootFinder`` object called ``finder``. This is made OpenMP ``threadprivate`` so that it may be used simultaneously by all threads. The first step is to initialize ``finder``---the ``isInitialized`` method tells us if this has already happened. The most important step is to specify the function that will evaluate :math:`f(x)`. This is done via the ``rootFunction`` method---once done, the ``rootFinder`` object is marked as initialized (and the ``isInitialized`` method will return ``true``). All other initialization steps are optional. In this example, we use the ``type`` method to specify that the ``Brent`` algorithm should be used for root finding. Any valid `GSL-supported root finding algorithm <http://www.gnu.org/software/gsl/manual/html_node/Root-Bracketing-Algorithms.html>`_ can be used. We then use the ``tolerance`` method to specify both the absolute and relative tolerances in the :math:`x` variable that must be attained to declare the root to be found. Both arguments are optional---default values of :math:`10^{-10}` will be used if either tolerance is not specified.

The final step of initialization is to call the ``rangeExpand`` method. This specifies how the initial guessed value or range for :math:`x` should be expanded to bracket the root. If you plan to always specify an initial range, and know that it will always bracket the root, you do not need to specify how the range should be expanded. In this case we've specified that range expansion is multiplicative---that is, the lower and upper values of :math:`x` defining the range will be multiplied by fixed factors until the root is bracketed---via the ``rangeExpandType=rangeExpandMultiplicative`` option. Alternatively, additive expansion is possible using ``rangeExpandType=rangeExpandAdditive``. The factors by which to multiply the lower and upper bounds of the range (or the factor to add in the case of additive expansion) are specified by the ``rangeExpandDownward`` and ``rangeExpandUpward`` options. It is possible to specify absolute lower/upper limits to the range via the ``rangeDownwardLimit`` and ``rangeUpwardLimit`` options. The range will not be expanded beyond these limits---if the root cannot be bracketed without exceeding these limits an error condition will occur. Finally, it is possible to indicate the expected sign of :math:`f(x)` at the lower and/or upper limits via the ``rangeExpandDownwardSignExpect`` and ``rangeExpandUpwardSignExpect`` options. Valid settings are ``rangeExpandSignExpectNegative``, ``rangeExpandSignExpectPositive``, and ``rangeExpandSignExpectNone`` (the default---implying that there is no expectation for the sign). If the sign of :math:`f(x)` is specified, then range expansion will stop once the expected sign is found. This can often improve efficiency, by allowing the range expander to expand the range in only one direction, resulting in a narrower range in which to search for the root.

Finally, we use the ``find`` method to return the value of the root. The first argument to ``find`` is the name of the function that evaluates :math:`f(x)`. Additionally, we must supply either ``rootGuess`` (a scalar value guess to use as the initial value for both the lower and upper values of the range---note that range expansion must be allowed in this case), or ``rootRange`` (a two-element array to use as the initial lower and upper values of the range bracketing the root).

The function evaluating :math:`f(x)` must have a form compatible with that shown for ``myRootFunction`` in the above example.

.. _manual-sec-codeUniqueLabels:

Computation Dependencies and Data Files
---------------------------------------

In many situations, some module in Galacticus might want to perform a calculation and then store the results to a file so that they can be reused later. A good example is the :galacticus-class:`transferFunctionCAMB` transfer function model, which computes a transfer function using  CAMB and stores this function in a file so that it can be re-read next time, avoiding the need to recompute the transfer function. A problem arises in such cases as the calculation may depend on the values of parameters (in our example, the transfer function will depend on cosmological parameters for example). We would like to record which parameter values this calculation refers to, perhaps encoding these into the file name, so that we can reuse these data in a future run only if the parameter values are unchanged. Given the modular nature of Galacticus it is impossible to know in advance which parameters will be relevant (e.g. does the cosmological parameter implementation have a parameter that describes a time varying equation of state for dark energy?).

To address this problem, Galacticus provides a mechanism to generate a unique descriptor for a given object. This descriptor encodes the parameter used to construct the object, and recursively includes the parameters used to construct any other object which is composited. A long-form (human readable) descriptor is returned by the ``descriptor`` method associated with all ``functionClass`` objects. Additionally, the ``hashedDescriptor`` method will return an MD5 hash of the descriptor, which will be unique (up to collisions) and can be used to identify the object both internally and, for example, when used as a suffix to file names. If the optional ``includeSourceDigest`` argument is set to true in the ``hashedDescriptor`` method then the hashed descriptor will include a hash of the source code of the object (and all composited objects) such that the descriptor will change should the source code be changed.

Piecewise Approximations and Their Boundaries
---------------------------------------------

Many closed-form results in Galacticus are evaluated piecewise: a series expansion at small argument, a full expression in between, and sometimes a second series at large argument. The series exist because the full expression loses accuracy at the extremes, usually to cancellation between terms which are individually far larger than their sum. This is a sound pattern, but the boundaries between the branches must be chosen by *measuring* where the branches cross, not by eye.

Three cases found in 2026 illustrate what goes wrong otherwise. In :galacticus-class:`massDistributionBurkert` the enclosed mass switched to its series below :math:`10^{-4} r_\mathrm{s}`, but the exact expression is already wrong by :math:`6\times 10^{-5}` there, because its terms are of order :math:`R` while their sum is of order :math:`R^3`; the band from :math:`10^{-4}` to :math:`10^{-2} r_\mathrm{s}` was served accurately by neither branch. In :galacticus-class:`massDistributionCuspNFW` a simplified solution was used out to :math:`10^{-3} r_\mathrm{s}`, where it is wrong by :math:`1.2\times 10^{-3}` and the full solution is accurate to :math:`10^{-9}`. In :galacticus-class:`kinematicsDistributionZhao1996` the large-radius series took over at :math:`100 r_\mathrm{s}`, by which point the full solution had degraded to :math:`3\times 10^{-7}` while the series it replaced was accurate to :math:`8\times 10^{-10}`.

In each case the boundary sat well past the point at which the other branch had become the better of the two, and in each case the error was invisible to the existing tests, which compared the profile against its own numerical integrals and so shared the same expressions.

When adding or reviewing such a branch:

* Evaluate both branches against an independent reference across the region where either might be used, and place the boundary where their errors are comparable. The reference must not be the branches themselves.

* Record the measured accuracy of each branch at the boundary in a comment, so that the choice can be checked later without repeating the analysis.

* Do not build the reference by comparing one branch against the other. A full expression which has lost six digits to cancellation will make a perfectly good series look broken, and vice versa.

* Test at radii, temperatures or energies which fall *inside* each branch and at the boundaries themselves. A test which samples only the middle of the range cannot see any of this.

.. _manual-sec-Optimization:

Optimization
------------

In designing Galacticus, we opted for simplicity and clarity over speed. However, there are numerous parts of the code where optimization has been performed without a significant loss of clarity. In this section we discuss some of the techniques used.

Unique IDs and Stored Properties
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Frequently, a given property of a node may be required in many different aspects of the calculation. For example, the dark matter halo virial radius is used extensively in several distinct calculations within Galacticus. Frequently such calculations are performed for the same node, with the same properties several times\ [#]_. Obviously this is inefficient. It can be advantageous in such cases to store the result of a calculation and, if the function is called again with the same unchanged node to simply return the stored value. Galacticus facilitates this by two features.

The first feature is the "unique ID"---an integer number assigned to each node in Galacticus and which uniquely identifies a node (i.e. no two nodes processed in a Galacticus run will have the same unique ID). This number, which can be retrieved using the ``uniqueID`` property of a tree node, can be recorded each time a function is called. If called again for a node with the same unique ID as the previous call, the function can simply return the same answer as on the previous call.

The second feature accounts for the fact that the properties of a node will change, so even if a function is called on a node with the same unique ID it may occasionally need to recompute its result. Galacticus provides a calculation reset task (see Section :galacticus-ref:`autoHook`). All such tasks are performed just prior to the computation of derivatives for a node being evolved. A function can register a calculation reset task and use it to flag that it must update its calculations even if called again with the same node.

.. _manual-sec-onceOnlyInitialization:

Once-Only Initialization Under OpenMP
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A common pattern in Galacticus is a module holding static, read-only data (atomic data, chemical structures, filter transmissions, tabulated databases) which must be read from file exactly once, no matter how many OpenMP threads are running. The obvious implementation guards the initialization with a named critical section:

.. code-block:: fortran

     !$omp critical(myDataInitialize)
     if (.not.myDataInitialized) then
        ! ...read the data...
        myDataInitialized=.true.
     end if
     !$omp end critical(myDataInitialize)

This is correct, but it takes the lock on **every** call, including the overwhelmingly common case where the data are already loaded and nothing needs to be done. Named critical sections are *global* locks, so when such an initializer is called from a hot path---particularly one reached during ODE evolution---and the model is run with a large number of threads, the resulting contention can dominate the run time. The problem was found in ``Atomic_Data_Initialize`` (``source/atomic/data.F90``), which is called from every public entry point of the ``Atomic_Data`` module, several of which are reached for every element, for every derivative evaluation.

The fix is a double-checked lock, but the *naive* form of it---simply testing the shared ``myDataInitialized`` flag before taking the lock---is a data race under the OpenMP memory model. An unsynchronized read of the flag establishes no happens-before relationship with the initializing thread's writes, so a thread which observes the flag as ``.true.`` has no guarantee that it will also observe the data those writes produced; the compiler and hardware are both free to reorder around the unsynchronized read.

Galacticus therefore uses a ``threadprivate`` flag recording that *this thread* has already passed through the critical section:

.. code-block:: fortran

     logical :: myDataInitialized      =.false.
     logical :: myDataInitializedThread=.false.
     !$omp threadprivate(myDataInitializedThread)
     ...
     if (myDataInitializedThread) return
     !$omp critical(myDataInitialize)
     if (.not.myDataInitialized) then
        ! ...read the data...
        myDataInitialized=.true.
     end if
     !$omp end critical(myDataInitialize)
     myDataInitializedThread=.true.

The ordering is supplied by the flush implied on exit from the critical section, which the code already relies upon: any thread which has left that section is guaranteed to see the fully-initialized data, so it need never enter it again. Each thread therefore acquires the lock exactly once for the lifetime of the run, and the hot path reduces to a load of a thread-local logical---no fence, no shared cache line, and no possibility of false sharing.

This form also fails safe. OpenMP guarantees the persistence of ``threadprivate`` values between parallel regions only under certain conditions (unchanged team size, dynamic thread adjustment disabled). If those conditions are not met the per-thread flag can only revert to ``.false.``, never spuriously to ``.true.``, so the worst outcome is one redundant---and harmless---lock acquisition, not an unsynchronized read of uninitialized data.

An alternative is to keep the shared flag and read it via ``!$omp atomic read seq_cst``, pairing it with an ``!$omp atomic write seq_cst`` when the flag is set; the listless flush implied by the ``seq_cst`` clause supplies the necessary release/acquire pair. This is also correct, and is preferable when a per-thread flag is inconvenient, but it pays a full memory fence on every call, so the ``threadprivate`` form is preferred on genuinely hot paths. (See Section :galacticus-ref:`eventHooksLocking` for a related case, where an atomic read replaces a read/write lock on a hot dispatch path.)

Two points to note when writing such an initializer. First, the double check is *not* optional: the test inside the critical section must be retained, since several threads may pass the outer test before any of them acquires the lock. Omitting it allows two threads to run the initialization concurrently, which typically manifests as an attempt to allocate an already-allocated array. Second, the guard should be placed so that the fast path returns before any other work is done; in particular, an initializer called from several public entry points of the same module may be reached more than once per logical operation, so the fast path must be genuinely cheap.

Global Functions
----------------

In very exceptional circumstances it is necessary to subvert the module hierarchy used by Galacticus to permit one module to call a function in a higher level module\ [#]_. Examples of where this approach is necessary usually involve initial bootstrapping (i.e. to establish halo density contrasts, which requires knowledge of the halo density profile, which in turn requires knowledge of the halo density contrast…).

Galacticus provides for global functions which facilitate this---specifically, it is possible to generate function pointers to higher level functions which are accessible via a very low-level module. To create a globally callable copy of a function use add the follow prior to the function definition:

.. code-block:: none

     !![
     <functionGlobal>
      <unitName>myFunction</unitName>
      <type>double precision</type>
      <arguments>double precision , intent(in   ) :: mass, time</arguments>
     </functionGlobal>
     !!]

Here, ``myFunction`` is the name of the function to make global, while the ``type`` and ``arguments`` (of which there may be more than one) elements are used to generate a suitable interface for the function. At run-time, a pointer to this function is then available from the ``Functions_Global`` module, named ``myFunction_``. Note that ``Functions_Global_Set`` provided by the ``Functions_Global_Utilities`` module must be called once to initialize these global function pointers prior to their use.

The supporting code is synthesized by the ``functionsGlobal`` directive, which appears exactly twice: ``<functionsGlobal type="pointers"/>`` (in the ``Functions_Global`` module) expands to the procedure pointer declarations for every ``functionGlobal`` directive in the source, while ``<functionsGlobal type="establish"/>`` (in ``Functions_Global_Utilities``) expands to the code which associates each pointer with its target function. This is internal build infrastructure---to make a function globally callable only the ``functionGlobal`` directive above is needed.

Establishing a global function links in the module that provides it, together with everything that module depends on. Since global functions exist to break circular dependencies, their providers sit high in the dependency tree, and establishing all of them links almost all of Galacticus. A program which needs only some global functions (a unit test, for example) can instead establish just those provided by named modules:

.. code-block:: fortran

   !![
   <functionsGlobal type="establish" modules="State"/>
   !!]

The ``modules`` attribute lists module names separated by commas or spaces; naming a module which provides no global functions is an error. A global function which is called before it has been established reports an error naming it.

Galacticus Metadata
-------------------

Galacticus can collect metadata on its own activity. This is useful for profiling the code for example.

OpenMP Critical Section Wait Times
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Galacticus makes use of :term:`OpenMP` for parallel operation. :term:`OpenMP` ``critical`` sections are used throughout to limit access to parts of the code which must be executed in serial. Threads will block at each ``critical`` section if another thread is currently within it. Galacticus can profile the amount of time spent waiting at each named :term:`OpenMP` ``critical`` section across all threads. To enable this profiling Galacticus should be compiled with ``-DOMPPROFILE`` added to the compile options (in ``GALACTICUS_FCFLAGS``). This will cause profiling instructions to be added to the source code prior to compilation. When this instrumented executable is run an ``metaData/openMP/`` group will be added to the output file. This group contains two datasets, ``criticalSectionNames`` and ``criticalSectionWaitTimes``. The first lists the names of all named :term:`OpenMP` ``critical`` sections, while the second lists the total number of seconds (across all threads) spent waiting at each section. A script is provided to analyze this metadata:

.. code-block:: none

   ./scripts/aux/openMPCriticalWaitProfile.py <modelFileName>

This script will analyze the :term:`OpenMP` ``critical`` section wait time metadata in the named file, reporting the total time spent waiting at critical sections followed by a rank ordered list of the top ten sections by wait time. This can be useful for assessing whether optimization might help to reduce :term:`OpenMP` ``critical`` section wait times.

Enumerations
------------

Enumerations are used to communicate options to many functions in Galacticus. All available enumerations, along with their members, are described below.

Defined Constants
-----------------

Galacticus defines numerous constants, including mathematical constants (e.g. :math:`\pi`), physical constants (e.g. the speed of light), unit conversions (e.g. Angstroms to meters), and prefixes (e.g. "kilo", "mega", etc.). These should be used whenever a constant is needed in the code---it is bad practice to use the numerical value of a constant directly in the code\ [#]_.

All defined constants are described below, along with references to their source, and the name of the module in which the constant is defined. To import a constant into a function, you would add a ``use`` statement. For example, for the constant :math:`\pi`, you would use:

.. code-block:: none

      use :: Numerical_Constants_Math, only : Pi

after which you can use this constant, e.g.:

.. code-block:: none

      volumeSphere=4.0d0*Pi/3.0d0*radiusSphere**3

Defining New Constants
~~~~~~~~~~~~~~~~~~~~~~

New constants are defined using the ``constant`` directive, placed in the declaration section of a module (most constants live in the modules under ``source/numerical/constants/``). The directive expands to a Fortran ``parameter`` declaration, and additionally provides the metadata (description, units, reference) from which the tables of constants in this documentation are generated. For example:

.. code-block:: none

    !![
    <constant variable="atomicMassHydrogen" value="1.0078250322d0" symbol="A_{^1\mathrm{H}}" units="amu" unitsInSI="1.66053906892e-27" description="Atomic mass of the $^1$H isotope of hydrogen." reference="Commission on Isotopic Abundances and Atomic Weights" referenceURL="https://www.ciaaw.org/hydrogen.htm" group="atomic"/>
    !!]

The directive accepts the following attributes:

``variable``
   *(required)* The name of the constant.

``value``
   The value of the constant. Alternatively, the value may be extracted automatically from a GSL header by giving ``gslSymbol`` and ``gslHeader`` attributes (or from a Linux kernel header via ``kernelSymbol`` and ``kernelHeader``)---at build time a small C program is compiled and run to extract the value, ensuring it stays synchronized with the library. A kernel symbol whose value is a pointer rather than an integer (such as ``SIG_IGN``, a signal handler) also needs ``kernelSymbolPointer="true"``, which gives the value of the pointer converted to an integer. For GSL enumerations, use ``type="enum"`` together with a ``members`` attribute listing the enumeration members.

``description``
   *(required)* A description of the constant, used in this documentation.

``reference``, ``referenceURL``
   *(required/optional)* The source of the value of the constant, and a URL for it.

``symbol``
   *(optional)* The mathematical symbol for the constant (in LaTeX math syntax).

``units``, ``unitsInSI``
   *(optional)* The units of the constant, and the value of those units in the SI system.

``group``
   *(optional)* One or more (comma-separated) groups into which the constant should be collected in the documentation.

``externalDescription``
   *(optional)* A URL giving an external description of the constant.

Indicating Units of Defined Constants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The unit system in which a constant is defined should be indicated by a suffix starting with an underscore. The default, which requires no suffix, is the SI system. So, for example, the defined constant ``massSolar`` (which has no suffix) will be in SI units of kilograms. The defined constant ``lymanSeriesLimitWavelengthHydrogen_atomic`` is in the "atomic" unit system, so will be in units of Angstroms.

Currently defined unit systems are:

no suffix:
   With no suffix, the defined constant is in the `SI <https://en.wikipedia.org/wiki/International_System_of_Units>`_ unit system.

``_internal``:
   The "internal" suffix indicates a defined constant is in Galacticus's internal unit system of :math:`\mathrm{M}_\odot`, Mpc, Gyr, and km/s.

``_atomic``:
   The "atomic" suffix indicates atomic units (Å).

``_cgs``:
   The "cgs" suffix indicates a defined constant is in the `CGS <https://en.wikipedia.org/wiki/Centimetre%E2%80%93gram%E2%80%93second_system_of_units>`_ unit system.

.. _manual-sec-definedConstants:

Available Defined Constants
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Classes
-------

The return type of each method, and the interfaces (i.e. the types and names of its arguments) are specified for each method of each object. A "``void``" return type indicates a subroutine.

.. _manual-sec-functionClassAll:

Methods available to all ``functionClass``\ es
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Although not methods directly bound to the ``functionClass`` class, the following methods will be automatically created for all child classes of ``functionClass`` when they are built by Galacticus.

   ``autoHook`` Insert any event hooks required by this object.

   * Return type: ``void``
   * Interface: ``()``

   ``deepCopy``  Perform a deep copy of the object. Here, ``<functionClassBase >`` refers to the base class of the created ``functionClass`` child.

   * Return type: ``void``
   * Interface: ``(destination)``

     ``class(<functionClassBase>), intent(inout) :: destination``

   ``deepCopyReset`` Reset deep copy pointers in this object and any objects that it uses.

   * Return type: ``void``
   * Interface: ``()``

   ``descriptor`` Return an input parameter list descriptor which could be used to recreate this object.

   * Return type: ``void``
   * Interface: ``(descriptor, includeClass)``

     ``type(inputParameters), intent(inout) :: descriptor``

     ``logical, intent(in   ), optional :: includeClass``

   ``hashedDescriptor`` Return a hash of the descriptor for this object, optionally include the source code digest in the hash.

   * Return type: ``type(varying_string)``
   * Interface: ``(descriptor, includeClass)``

     ``logical, intent(in   ), optional :: includeSourceDigest``

   ``objectType`` Return the type of the object.

   * Return type: ``type(varying_string)``
   * Interface: ``()``

   ``stateRestore`` Restore the state of this object from file.

   * Return type: ``void``
   * Interface: ``(stateFile, gslFile, stateOperationID)``

     ``integer, intent(in   ) :: stateFile``

     ``type(c_ptr), intent(in   ) :: gslStateFile``

     ``integer(c_size_t), intent(in   ) :: stateOperationID``

   ``stateStore`` Store the state of this object to file.

   * Return type: ``void``
   * Interface: ``(stateFile, gslFile, stateOperationID)``

     ``integer, intent(in   ) :: stateFile``

     ``type(c_ptr), intent(in   ) :: gslStateFile``

     ``integer(c_size_t), intent(in   ) :: stateOperationID``

.. [#] At this time the Galacticus code base is being transitioned to use this approach.
.. [#] For example, Galacticus's ODE solver will fix the properties of a node and then request that derivatives of all properties be computed. Some functions will then be called multiple times for the same node with unchanged properties.
.. [#] This usually arises because circular dependencies would arise if the called function were placed in a lower level module.
.. [#] Both because it is prone to mistakes (the more times a numerical value is used directly, the more chances there are for typos and other errors), and because using a named constant makes it much easier to understand *what* the code is doing and *why*.
