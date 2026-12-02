!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026
!!    Andrew Benson <abenson@carnegiescience.edu>
!!
!! This file is part of Galacticus.
!!
!!    Galacticus is free software: you can redistribute it and/or modify
!!    it under the terms of the GNU General Public License as published by
!!    the Free Software Foundation, either version 3 of the License, or
!!    (at your option) any later version.
!!
!!    Galacticus is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!    GNU General Public License for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020
!!    Andrew Benson <abenson@carnegiescience.edu>
!!
!! This file is part of Galacticus.
!!
!!    Galacticus is free software: you can redistribute it and/or modify
!!    it under the terms of the GNU General Public License as published by
!!    the Free Software Foundation, either version 3 of the License, or
!!    (at your option) any later version.
!!
!!    Galacticus is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!    GNU General Public License for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

!+    Contributions to this file made by: Andrew Benson, Claude.

  !!{RST
  Implements a merger tree constructor class which constructs a merger tree given a full specification in XML.
  !!}

  use :: FoX_DOM                 , only : node
  use :: IO_XML                  , only : xmlNodeList
  use :: Numerical_Random_Numbers, only : randomNumberGeneratorClass
  use :: Merger_Tree_Seeds       , only : mergerTreeSeedsClass
  use :: Resource_Manager        , only : resourceManager

  !![
  <mergerTreeConstructor name="mergerTreeConstructorFullySpecified" docformat="rst">
   <description>
   A merger tree constructor class which constructs a merger tree given a full specification in XML. This class will construct a merger tree, and set properties of components in each node, using a description read from an XML document. The document is specified via the ``[fileName]`` input parameter.

   The tree specification document looks as follows:

   .. code-block:: none

      &lt;!-- Simple initial conditions test case --&gt;
      &lt;initialConditions&gt;

        &lt;node&gt;
          &lt;index&gt;2&lt;/index&gt;
          &lt;parent&gt;1&lt;/parent&gt;
          &lt;firstChild&gt;-1&lt;/firstChild&gt;
          &lt;sibling&gt;-1&lt;/sibling&gt;
          &lt;basic&gt;
            &lt;time&gt;1.0&lt;/time&gt;
            &lt;timeLastIsolated&gt;1.0&lt;/timeLastIsolated&gt;
            &lt;mass&gt;1.0e12&lt;/mass&gt;
            &lt;accretionRate&gt;7.9365079e9&lt;/accretionRate&gt;
          &lt;/basic&gt;
          &lt;spin&gt;
            &lt;spin&gt;0.1&lt;/spin&gt;
          &lt;/spin&gt;
          &lt;disk&gt;
            &lt;massGas&gt;1.0e10&lt;/massGas&gt;
            &lt;angularMomentum&gt;1.0e10&lt;/angularMomentum&gt;
            &lt;abundancesGas&gt;
      	&lt;metals&gt;1.0e9&lt;/metals&gt;
      	&lt;Fe&gt;1.0e9&lt;/Fe&gt;
            &lt;/abundancesGas&gt;
          &lt;/disk&gt;
        &lt;/node&gt;

        &lt;node&gt;
          &lt;index&gt;1&lt;/index&gt;
          &lt;parent&gt;-1&lt;/parent&gt;
          &lt;firstChild&gt;2&lt;/firstChild&gt;
          &lt;sibling&gt;-1&lt;/sibling&gt;
          &lt;basic&gt;
            &lt;time&gt;13.8&lt;/time&gt;
            &lt;timeLastIsolated&gt;13.8&lt;/timeLastIsolated&gt;
            &lt;mass&gt;1.1e12&lt;/mass&gt;
            &lt;accretionRate&gt;7.8125e9&lt;/accretionRate&gt;
          &lt;/basic&gt;
          &lt;position&gt;
            &lt;position&gt;1.23&lt;/position&gt;
            &lt;position&gt;6.31&lt;/position&gt;
            &lt;position&gt;3.59&lt;/position&gt;
          &lt;/position&gt;
        &lt;/node&gt;

      &lt;/initialConditions&gt;

   The document consists of a set of ``node`` elements, each of which defines a single node in the merger tree. Each ``node`` element must specify the ``index`` of the node, along with the index of the node's ``parent``, ``firstChild``, and ``sibling``.

   Each ``node`` element may contain elements which specify the properties of a component in the node. For example, a ``basic`` element will specify properties of the "basic" component. If multiple elements for a given component type are present, then multiple instances of that component will be created in the node.

   Within a component definition element scalar properties are set using an element with the same name as that property (e.g. ``mass`` in the ``basic`` components in the above example). Rank-1 properties are set using a list of elements with the same name as the property (e.g. ``position`` in the ``position`` component in the above example) - one element per value. A single element holding several values, such as

   .. code-block:: none

      &lt;position&gt;1.23 6.31 3.59&lt;/position&gt;

   is *not* a valid way to specify a rank-1 property, and will be reported as an error naming the node, component, and property concerned.

   For composite properties (e.g. abundances), the specification element should contain sub-elements that specify each property of the composite. Currently only the ``abundances`` object supports specification in this way, as detailed below:

   ``abundances``
      (See ``abundancesGas`` in the above example.) The total metal content is specified via a ``metals`` element. If other elements are being tracked, their content is specified via an element with the short-name of the element (e.g. ``Fe`` for iron).

   The parameter ``[countRealizations]`` (defaulting to 1) controls how many merger tree realizations are simulated for each input tree.
   </description>
   <stateStorable>
    <!-- Not stored: trees - nodes of the tree document, set by the constructor and never changed afterwards. -->
    <exclude variables="trees"/>
   </stateStorable>
   <runTimeFileDependencies paths="fileName"/>
  </mergerTreeConstructor>
  !!]
  type, extends(mergerTreeConstructorClass) :: mergerTreeConstructorFullySpecified
     !!{RST
     A class implementing merger tree construction from a full specification of the tree in XML.
     !!}
     private
     class  (randomNumberGeneratorClass), pointer                   :: randomNumberGenerator_ => null()
     class  (mergerTreeSeedsClass      ), pointer                   :: mergerTreeSeeds_       => null()
     type   (varying_string            )                            :: fileName
     type   (resourceManager           )                            :: documentManager
     type   (documentContainer         ), pointer                   :: document               => null()
     type   (xmlNodeList               ), allocatable, dimension(:) :: trees
     integer(c_size_t                  )                            :: treeCount                       , countRealizations
   contains
     final     ::              fullySpecifiedDestructor
     procedure :: construct => fullySpecifiedConstruct
  end type mergerTreeConstructorFullySpecified

  type :: documentContainer
     !!{RST
     A container for XML documents.
     !!}
     private
     type(node), pointer :: doc => null()
   contains
     final :: documentContainerDestructor
  end type documentContainer

  interface mergerTreeConstructorFullySpecified
     !!{RST
     Constructors for the :galacticus-class:`mergerTreeConstructorFullySpecified` merger tree constructor class.
     !!}
     module procedure fullySpecifiedConstructorParameters
     module procedure fullySpecifiedConstructorInternal
  end interface mergerTreeConstructorFullySpecified

contains

  function fullySpecifiedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`mergerTreeConstructorFullySpecified` merger tree constructor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (mergerTreeConstructorFullySpecified)                :: self
    type   (inputParameters                    ), intent(inout) :: parameters
    class  (randomNumberGeneratorClass         ), pointer       :: randomNumberGenerator_
    class  (mergerTreeSeedsClass               ), pointer       :: mergerTreeSeeds_
    type   (varying_string                     )                :: fileName
    integer(c_size_t                           )                :: countRealizations

    !![
    <inputParameter docformat="rst">
      <name>fileName</name>
      <description>
      The name of the file containing the merger tree specification.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>countRealizations</name>
      <description>
      The number of realizations of each tree to generate.
      </description>
      <source>parameters</source>
      <defaultValue>1_c_size_t</defaultValue>
    </inputParameter>
    <objectBuilder class="randomNumberGenerator" name="randomNumberGenerator_" source="parameters"/>
    <objectBuilder class="mergerTreeSeeds"       name="mergerTreeSeeds_"       source="parameters"/>
    !!]
    self=mergerTreeConstructorFullySpecified(fileName,countRealizations,randomNumberGenerator_,mergerTreeSeeds_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="randomNumberGenerator_"/>
    <objectDestructor name="mergerTreeSeeds_"      />
    !!]
    return
  end function fullySpecifiedConstructorParameters

  function fullySpecifiedConstructorInternal(fileName,countRealizations,randomNumberGenerator_,mergerTreeSeeds_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`mergerTreeConstructorFullySpecified` merger tree constructor class.
    !!}
    use :: Error             , only : Error_Report
    use :: IO_XML            , only : XML_Get_Elements_By_Tag_Name, XML_Parse
    use :: File_Utilities    , only : File_Exists
    use :: Display           , only : displayGreen                , displayReset
    use :: ISO_Varying_String, only : varying_string              , var_str     , operator(//)
    implicit none
    type   (mergerTreeConstructorFullySpecified)                         :: self
    type   (varying_string                     ), intent(in   )          :: fileName
    integer(c_size_t                           ), intent(in   )          :: countRealizations
    class  (randomNumberGeneratorClass         ), intent(in   ), target  :: randomNumberGenerator_
    class  (mergerTreeSeedsClass               ), intent(in   ), target  :: mergerTreeSeeds_
    class  (*                                  )               , pointer :: dummyPointer_
    integer                                                              :: ioErr
    type   (varying_string                     )                         :: message
    !![
    <constructorAssign variables="fileName, countRealizations, *randomNumberGenerator_, *mergerTreeSeeds_"/>
    !!]

    !$omp critical (FoX_DOM_Access)
    if (.not.associated(self%document)) allocate(self%document)
    ! Parse the merger tree file.
    self%document%doc => XML_Parse(self%fileName,iostat=ioErr)
    if (ioErr /= 0) then
       message=var_str("unable to read or parse fully-specified merger tree file ")//"'"//self%fileName//"'"
       if (File_Exists(self%fileName)) then
          message=message//char(10)//displayGreen()//"HELP:"//displayReset()//" check that the XML in this file is valid (e.g. `xmllint --noout "//self%fileName//"` will display any XML errors"
       else
          message=message//" - file does not exist"
       end if
       call Error_Report(message//{introspection:location})
    end if
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    dummyPointer_        => self%document
    self%documentManager =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    ! Get the list of trees.
    call XML_Get_Elements_By_Tag_Name(self%document%doc,"tree",self%trees)
    ! Count the number of trees.
    self%treeCount=+size(self%trees            ,kind=c_size_t) &
         &         *     self%countRealizations
    if (self%treeCount <= 0) call Error_Report('no trees were specified'//{introspection:location})
    !$omp end critical (FoX_DOM_Access)
    return
  end function fullySpecifiedConstructorInternal

  subroutine fullySpecifiedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerTreeConstructorFullySpecified` merger tree constructor class.
    !!}
    implicit none
    type(mergerTreeConstructorFullySpecified), intent(inout) :: self

    !![
    <objectDestructor name="self%randomNumberGenerator_"/>
    <objectDestructor name="self%mergerTreeSeeds_"      />
    !!]
    return
  end subroutine fullySpecifiedDestructor

  function fullySpecifiedConstruct(self,treeNumber,finished) result(tree)
    !!{RST
    Construct a fully-specified merger tree.
    !!}
    use            :: Display           , only : displayIndent               , displayUnindent, displayVerbosity, verbosityLevelInfo, &
         &                                        displayGreen               , displayReset
    use            :: FoX_DOM           , only : node
    use            :: Error             , only : Error_Report
    use            :: Galacticus_Nodes  , only : mergerTree                  , treeNode       , treeNodeList
    use            :: IO_XML            , only : XML_Get_Elements_By_Tag_Name
    use, intrinsic :: ISO_C_Binding     , only : c_size_t
    use            :: ISO_Varying_String, only : var_str                     , operator(//)   , varying_string  , assignment(=)
    use            :: Kind_Numbers      , only : kind_int8
    use            :: Sorting           , only : sort
    use            :: String_Handling   , only : operator(//)
    implicit none
    type   (mergerTree                         ), pointer                     :: tree
    class  (mergerTreeConstructorFullySpecified), intent(inout)               :: self
    integer(c_size_t                           ), intent(in   )               :: treeNumber
    logical                                     , intent(  out)               :: finished
    type   (treeNodeList                       ), allocatable  , dimension(:) :: nodeArray
    type   (node                               ), pointer                     :: treeDefinition, nodeDefinition
    type   (xmlNodeList                        ), allocatable  , dimension(:) :: nodes
    logical                                     , allocatable  , dimension(:) :: nodeVisited
    integer                                     , allocatable  , dimension(:) :: nodeStack
    integer(kind_int8                          ), allocatable  , dimension(:) :: nodeIndices
    integer                                                                   :: i             , nodeCount       , &
         &                                                                       j             , countStack
    integer(kind_int8                          )                              :: indexValue    , treeNumberActual

    ! Read one tree.
    if (treeNumber > 0_c_size_t .and. treeNumber <= self%treeCount) then
       treeNumberActual=+(                      &
            &             +   treeNumber        &
            &             -   1_kind_int8       &
            &            )                      &
            &           /self%countRealizations &
            &           +     1_kind_int8
       !$omp critical (FoX_DOM_Access)
       ! Select one tree.
       treeDefinition => self%trees(treeNumberActual-1_kind_int8)%element
       ! Get the list of nodes in this tree.
       call XML_Get_Elements_By_Tag_Name(treeDefinition,"node",nodes)
       nodeCount=size(nodes)
       if (nodeCount <= 0) call Error_Report('no nodes were specified'//{introspection:location})
       ! Create the tree.
       allocate(tree)
       ! Create an array of nodes.
       allocate(nodeArray(nodeCount))
       ! Iterate over nodes.
       do i=1,nodeCount
          ! Create the node.
          nodeArray(i)%node => treeNode(hostTree=tree)
          ! Get the node definition.
          nodeDefinition => nodes(i-1)%element
          ! Assign an index to the node.
          call nodeArray(i)%node%indexSet(indexNode(nodeDefinition,'index'))
       end do
       !$omp end critical (FoX_DOM_Access)
       ! Check that node indices are unique. Links are resolved by index, so a duplicated index would leave links to all but one of
       ! the nodes sharing it unresolvable.
       allocate(nodeIndices(nodeCount))
       do i=1,nodeCount
          nodeIndices(i)=nodeArray(i)%node%index()
       end do
       call sort(nodeIndices)
       do i=2,nodeCount
          if (nodeIndices(i) == nodeIndices(i-1))                                                                     &
               & call Error_Report(                                                                                   &
               &                   var_str("index ")//nodeIndices(i)//" is given to more than one node in the merger" &
               &                   //" tree file"//{introspection:location}                                           &
               &                  )
       end do
       deallocate(nodeIndices)
       ! Initialize the tree root to null.
       tree%index             =  int(treeNumber)
       tree%volumeWeight      =  1.0d0
       tree%initializedUntil  =  0.0d0
       tree%isTreeInitialized =  .false.
       tree%firstTree         => tree
       tree%nodeBase          => null()
       tree%event             => null()
       call tree%properties%initialize()
       ! Restart the random number sequence.
       allocate(tree%randomNumberGenerator_,mold=self%randomNumberGenerator_)
       !$omp critical(mergerTreeConstructFullySpecifiedDeepCopyReset)
       !![
       <deepCopyReset variables="self%randomNumberGenerator_"/>
       <deepCopy source="self%randomNumberGenerator_" destination="tree%randomNumberGenerator_"/>
       <deepCopyFinalize variables="tree%randomNumberGenerator_"/>
       !!]
       !$omp end critical(mergerTreeConstructFullySpecifiedDeepCopyReset)
       call self                 %randomSequenceNonDeterministicWarn(tree)
       call self%mergerTreeSeeds_%set                               (tree)
       ! Begin writing report.
       call displayIndent('Initial conditions of fully-specified tree',verbosityLevelInfo)
       ! Iterate over nodes.
       do i=1,nodeCount
          ! Get the node definition.
          !$omp critical (FoX_DOM_Access)
          nodeDefinition => nodes(i-1)%element
          ! Build parent pointers.
          indexValue=indexNode(nodeDefinition,'parent'        )
          nodeArray(i)%node%parent         => nodeLookup(nodeArray,indexValue)
          ! Build child pointers.
          indexValue=indexNode(nodeDefinition,'firstChild'    )
          nodeArray(i)%node%firstChild     => nodeLookup(nodeArray,indexValue)
          ! Build sibling pointers.
          indexValue=indexNode(nodeDefinition,'sibling'       )
          nodeArray(i)%node%sibling        => nodeLookup(nodeArray,indexValue)
          ! Build satellite pointers.
          indexValue=indexNode(nodeDefinition,'firstSatellite',required=.false.)
          nodeArray(i)%node%firstSatellite => nodeLookup(nodeArray,indexValue)
          !$omp end critical (FoX_DOM_Access)
          ! Assign the tree root node if this node has no parent.
          if (.not.associated(nodeArray(i)%node%parent)) then
             if (associated(tree%nodeBase)) call Error_Report('multiple root nodes found in the tree'//{introspection:location})
             tree%nodeBase => nodeArray(i)%node
          end if
          ! Build components.
          call nodeArray(i)%node%componentBuilder(nodeDefinition)
          ! Dump the node.
          if (displayVerbosity() > verbosityLevelInfo) call nodeArray(i)%node%serializeASCII()
       end do
       ! Finish writing report.
       call displayUnindent('done',verbosityLevelInfo)
       ! Check that we found a root node.
       if (.not.associated(tree%nodeBase)) call Error_Report('no root node was found'//{introspection:location})
       ! Check that every node specified in the file is reachable from the root of the constructed tree. A node which is
       ! specified but which is not the first child, sibling, or first satellite of any other node is simply absent from the
       ! tree - which, without this check, leaves the tree quietly incomplete. While walking the tree, also check that the links
       ! are consistent: each node must be reached exactly once (a node linked from two places, or a cycle of links, would
       ! otherwise send the tree walkers around it forever), and the parent of each node must be the node of which it is the
       ! first child or first satellite (or, for a sibling, the parent of the node of which it is the sibling).
       allocate(nodeVisited(nodeCount))
       allocate(nodeStack  (nodeCount))
       nodeVisited=.false.
       countStack =0
       call nodeMark(tree%nodeBase)
       do while (countStack > 0)
          j         =nodeStack(countStack)
          countStack=countStack-1
          call nodeMark(nodeArray(j)%node%firstChild    ,nodeArray(j)%node,'firstChild'    ,nodeArray(j)%node       )
          call nodeMark(nodeArray(j)%node%sibling       ,nodeArray(j)%node,'sibling'       ,nodeArray(j)%node%parent)
          call nodeMark(nodeArray(j)%node%firstSatellite,nodeArray(j)%node,'firstSatellite',nodeArray(j)%node       )
       end do
       do i=1,nodeCount
          if (.not.nodeVisited(i))                                                                                      &
               & call Error_Report(                                                                                     &
               &                   var_str("node ")//nodeArray(i)%node%index()//" is specified in the merger tree file" &
               &                   //" but is not reachable from the root of the tree"//char(10)//                      &
               &                   displayGreen()//"HELP:"//displayReset()//                                            &
               &                   " check that this node is named as the 'firstChild', 'sibling', or 'firstSatellite'" &
               &                   //" of some other node"//                                                            &
               &                   {introspection:location}                                                             &
               &                  )
       end do
       deallocate(nodeVisited)
       deallocate(nodeStack  )
       ! Destroy the node array.
       deallocate(nodeArray)
    else
       nullify(tree)
    end if
    finished=.not.associated(tree)
    return

  contains

    subroutine nodeMark(node_,nodeFrom,link,parentExpected)
      !!{RST
      Mark a node as reachable from the root of a fully-specified merger tree, and push it onto the stack of nodes whose own
      links have yet to be followed. Null pointers are ignored. If ``nodeFrom`` is present, the node was reached as the ``link``
      of ``nodeFrom``, and its parent must be ``parentExpected``. A node may be marked only once.
      !!}
      use :: Galacticus_Nodes, only : treeNode
      implicit none
      type     (treeNode      ), intent(in   ), pointer            :: node_
      type     (treeNode      ), intent(in   ), pointer , optional :: nodeFrom         , parentExpected
      character(len=*         ), intent(in   )          , optional :: link
      integer                                                      :: k
      logical                                                      :: parentMatches
      type     (varying_string)                                    :: parentDescription

      if (.not.associated(node_)) return
      if (present(nodeFrom)) then
         if (associated(parentExpected)) then
            parentMatches=associated(node_%parent,parentExpected)
         else
            parentMatches=.not.associated(node_%parent)
         end if
         if (associated(parentExpected)) then
            parentDescription=var_str("node ")//parentExpected%index()
         else
            parentDescription="absent (as that of the root node is)"
         end if
         if (.not.parentMatches)                                                                                            &
              & call Error_Report(                                                                                          &
              &                   var_str("node ")//node_%index()//" is the '"//link//"' of node "//nodeFrom%index()        &
              &                   //" in the merger tree file, but its 'parent' is not "//parentDescription//char(10)//     &
              &                   displayGreen()//"HELP:"//displayReset()//                                                 &
              &                   " a first child or first satellite must name as its 'parent' the node which links to it," &
              &                   //" and a sibling must name the same 'parent' as the node which links to it"//            &
              &                   {introspection:location}                                                                  &
              &                  )
      end if
      do k=1,nodeCount
         if (associated(nodeArray(k)%node,node_)) then
            if (nodeVisited(k))                                                                                                  &
                 & call Error_Report(                                                                                            &
                 &                   var_str("node ")//node_%index()//" is reached more than once (as the '"//link//"' of node " &
                 &                   //nodeFrom%index()//") in the merger tree file"//char(10)//                                 &
                 &                   displayGreen()//"HELP:"//displayReset()//                                                   &
                 &                   " check for a node named as the 'firstChild', 'sibling', or 'firstSatellite' of more"       &
                 &                   //" than one node, or for a cycle of such links"//                                          &
                 &                   {introspection:location}                                                                    &
                 &                  )
            nodeVisited(k         )=.true.
            countStack             =countStack+1
            nodeStack  (countStack)=k
            return
         end if
      end do
      return
    end subroutine nodeMark

    function indexNode(nodeDefinition,indexType,required)
      !!{RST
      Extract and return an index from a node definition as used when constructing fully-specified merger trees.
      !!}
      use :: FoX_Dom           , only : node                        , extractDataContent
      use :: Kind_Numbers      , only : kind_int8
      use :: IO_XML            , only : XML_Get_Elements_By_Tag_Name, XML_Extract_Error_Message
      use :: Error             , only : Error_Report
      use :: ISO_Varying_String, only : operator(//)
      implicit none
      integer  (kind=kind_int8)                             :: indexNode
      type     (node          ), intent(in   ), pointer     :: nodeDefinition
      character(len=*         ), intent(in   )              :: indexType
      logical                  , intent(in   ), optional    :: required
      type     (xmlNodeList   ), dimension(:) , allocatable :: indexElements
      type     (node          )               , pointer     :: indexElement
      integer                                               :: indexValue    , status
      !![
      <optionalArgument name="required" defaultsTo=".true." />
      !!]
      
      ! Find all matching tags.
      call XML_Get_Elements_By_Tag_Name(nodeDefinition,indexType,indexElements)
      if (size(indexElements) > 1) call Error_Report("multiple '"//trim(indexType)//"' indices specified for a node"//{introspection:location})
      if (size(indexElements) < 1) then
         if (required_) then
            call Error_Report("required index '"//trim(indexType)//"' not specified for a node"//{introspection:location})
         else
            indexNode=-1
            return
         end if
      end if
      ! Get the index element.
      indexElement => indexElements(0)%element
      ! Extract the value. Note that a status must always be requested here - without one the XML layer writes an uninformative
      ! message to standard error and stops the program with a zero exit status.
      call extractDataContent(indexElement,indexValue,iostat=status)
      if (status /= 0) call Error_Report(XML_Extract_Error_Message(status,indexType,0)//{introspection:location})
      ! Transfer to function result.
      indexNode=indexValue
      return
    end function indexNode

    function nodeLookup(nodeArray,indexValue) result (node)
      !!{RST
      Find the position of a node in the ``nodeArray`` array given its ``indexValue``.
      !!}
      use :: Error           , only : Error_Report
      use :: Galacticus_Nodes, only : treeNode    , treeNodeList
      use :: Kind_Numbers    , only : kind_int8
      implicit none
      type   (treeNode      ), pointer                     :: node
      type   (treeNodeList  ), dimension(:), intent(in   ) :: nodeArray
      integer(kind=kind_int8)              , intent(in   ) :: indexValue
      integer                                              :: i

      node => null()
      if (indexValue < 0_kind_int8) return
      do i=1,size(nodeArray)
         if (nodeArray(i)%node%index() == indexValue) then
            node => nodeArray(i)%node
            exit
         end if
      end do
      if (.not.associated(node)) call Error_Report('unable to find requested node'//{introspection:location})
      return
    end function nodeLookup

  end function fullySpecifiedConstruct

  subroutine documentContainerDestructor(self)
    !!{RST
    Destroy a ``documentContainer`` object.
    !!}
    use :: FoX_DOM, only : destroy
    implicit none
    type(documentContainer), intent(inout) :: self

    call destroy(self%doc)
    return
  end subroutine documentContainerDestructor
