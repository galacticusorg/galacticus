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

!!{RST
Implements a pruning-by-filter operator on merger trees.
!!}

!+ Contributions to this file made by: Andrew Benson, Claude.

  use :: Galactic_Filters, only : galacticFilterClass

  !![
  <mergerTreeOperator name="mergerTreeOperatorPruneByFilter" docformat="rst">
   <description>
   A merger tree operator class which prunes branches of merger trees prior to any evolution. Note that the sense of the filter is
   that nodes which *pass* ``[galacticFilter]`` are those which are *removed* from the tree, along with all of their
   progenitors. (To prune the complement---i.e. to retain only those nodes which pass some filter---wrap that filter in a
   :galacticus-class:`galacticFilterNot`.) This is intended for cases in which some earlier stage of tree initialization has
   identified nodes which should not be present in the tree, for example by labeling them (see
   :galacticus-class:`galacticFilterLabeled`).
   </description>
  </mergerTreeOperator>
  !!]
  type, extends(mergerTreeOperatorClass) :: mergerTreeOperatorPruneByFilter
     !!{RST
     A pruning-by-filter merger tree operator class.
     !!}
     private
     class  (galacticFilterClass), pointer :: galacticFilter_           => null()
     logical                               :: preservePrimaryProgenitor          , pruneAllProgenitors
   contains
     final     ::                        pruneByFilterDestructor
     procedure :: operatePreEvolution => pruneByFilterOperatePreEvolution
  end type mergerTreeOperatorPruneByFilter

  interface mergerTreeOperatorPruneByFilter
     !!{RST
     Constructors for the prune-by-filter merger tree operator class.
     !!}
     module procedure pruneByFilterConstructorParameters
     module procedure pruneByFilterConstructorInternal
  end interface mergerTreeOperatorPruneByFilter

contains

  function pruneByFilterConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the prune-by-filter merger tree operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (mergerTreeOperatorPruneByFilter)                :: self
    type   (inputParameters                ), intent(inout) :: parameters
    class  (galacticFilterClass            ), pointer       :: galacticFilter_
    logical                                                 :: preservePrimaryProgenitor, pruneAllProgenitors

    !![
    <inputParameter docformat="rst">
      <name>preservePrimaryProgenitor</name>
      <source>parameters</source>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, primary progenitor status is preserved even if the primary progenitor is pruned from the tree: a copy of the parent
      is inserted as its primary progenitor, so that no remaining progenitor is mistaken for the primary one. Has no effect if
      ``[pruneAllProgenitors]`` is true, since a node whose primary progenitor is pruned is then left with no progenitors at all.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>pruneAllProgenitors</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, when the primary progenitor of a node is pruned every remaining progenitor of that node is pruned also, leaving it
      with no progenitors at all. This is appropriate where passing ``[galacticFilter]`` means that the branch could not have
      formed: for example, halos labeled ``promptCuspUnformed`` by
      :galacticus-class:`nodeOperatorDarkMatterProfilePromptCusps`, since a prompt cusp forms from a smooth patch of the initial
      density field and so the halo which forms with it can have no progenitors. If false (the default), only the branch which
      passes the filter is pruned, and any remaining progenitor inherits primary progenitor status.
      </description>
    </inputParameter>
    <objectBuilder class="galacticFilter" name="galacticFilter_" source="parameters"/>
    !!]
    self=mergerTreeOperatorPruneByFilter(preservePrimaryProgenitor,pruneAllProgenitors,galacticFilter_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="galacticFilter_"/>
    !!]
    return
  end function pruneByFilterConstructorParameters

  function pruneByFilterConstructorInternal(preservePrimaryProgenitor,pruneAllProgenitors,galacticFilter_) result(self)
    !!{RST
    Internal constructor for the prune-by-filter merger tree operator class.
    !!}
    implicit none
    type   (mergerTreeOperatorPruneByFilter)                        :: self
    class  (galacticFilterClass            ), intent(in   ), target :: galacticFilter_
    logical                                 , intent(in   )         :: preservePrimaryProgenitor, pruneAllProgenitors
    !![
    <constructorAssign variables="preservePrimaryProgenitor, pruneAllProgenitors, *galacticFilter_"/>
    !!]

    return
  end function pruneByFilterConstructorInternal

  subroutine pruneByFilterDestructor(self)
    !!{RST
    Destructor for the prune-by-filter merger tree operator class.
    !!}
    implicit none
    type(mergerTreeOperatorPruneByFilter), intent(inout) :: self

    !![
    <objectDestructor name="self%galacticFilter_"/>
    !!]
    return
  end subroutine pruneByFilterDestructor

  subroutine pruneByFilterOperatePreEvolution(self,tree)
    !!{RST
    Perform a prune-by-filter operation on a merger tree.
    !!}
    use :: Galacticus_Nodes              , only : mergerTree                    , treeNode
    use :: Merger_Tree_Walkers           , only : mergerTreeWalkerIsolatedNodes
    use :: Merger_Trees_Pruning_Utilities, only : Merger_Tree_Prune_Clean_Branch, Merger_Tree_Prune_Uniqueify_IDs, Merger_Tree_Prune_Unlink_Parent
    implicit none
    class  (mergerTreeOperatorPruneByFilter), intent(inout), target :: self
    type   (mergerTree                     ), intent(inout), target :: tree
    type   (treeNode                       ), pointer               :: nodeNext   , nodeWork          , &
         &                                                             node       , nodeParent        , &
         &                                                             nodePrune
    type   (mergerTree                     ), pointer               :: currentTree
    type   (mergerTreeWalkerIsolatedNodes  )                        :: treeWalker
    logical                                                         :: didPruning , parentWillBePruned

    ! Iterate over trees.
    currentTree => tree
    do while (associated(currentTree))
       ! Walk the tree repeatedly until a walk finds nothing to prune. A single walk prunes every node which passes the filter at
       ! the moment it is visited. Since the walk is depth-first, a node is visited only after all of its progenitors, and so sees
       ! the result of pruning them. A further walk is made after any pruning, to catch any node made to pass the filter by
       ! pruning which happened after it was visited.
       didPruning=.true.
       do while (didPruning)
          didPruning=.false.
          ! Get the root node of the tree.
          node => currentTree%nodeBase
          if (self%galacticFilter_%passes(node)) then
             ! The base node itself is to be pruned. As we can not remove the base node, destroy all but this base node instead -
             ! leaving just the base node makes the tree inert (i.e. it can not do anything).
             call Merger_Tree_Prune_Clean_Branch(node)
             nodeWork => node%firstChild
             do while (associated(nodeWork))
                nodeNext => nodeWork%sibling
                call Merger_Tree_Prune_Clean_Branch(nodeWork)
                call nodeWork%destroyBranch()
                deallocate(nodeWork)
                nodeWork => nodeNext
             end do
             nullify(node%firstChild)
             nodeWork => node%firstSatellite
             do while (associated(nodeWork))
                nodeNext => nodeWork%sibling
                call Merger_Tree_Prune_Clean_Branch(nodeWork)
                call nodeWork%destroyBranch()
                deallocate(nodeWork)
                nodeWork => nodeNext
             end do
             nullify(node%firstSatellite)
          else
             ! Walk the tree, pruning branches. A branch which passes the filter is not pruned until the walker has stepped beyond
             ! it, since the walker finds its next node from the sibling and parent pointers of the current node. The walk
             ! therefore continues from the point at which the branch was pruned, rather than starting again from the beginning.
             nodePrune  => null()
             treeWalker =  mergerTreeWalkerIsolatedNodes(currentTree)
             do while (treeWalker%next(node))
                ! Prune any branch found on the previous step, now that the walker has moved beyond it.
                if (associated(nodePrune)) call pruneBranch()
                do
                   ! The base node is examined above, at the start of each walk.
                   if (.not.associated(node%parent)          ) exit
                   if (.not.self%galacticFilter_%passes(node)) exit
                   didPruning=.true.
                   ! Determine whether the parent will also be pruned - if it will, there is no need to preserve primary
                   ! progenitor status within it.
                   parentWillBePruned=self%galacticFilter_%passes(node%parent)
                   if (self%pruneAllProgenitors .and. node%isPrimaryProgenitorOf(node%parent)) then
                      ! The primary progenitor could not have formed, so neither could the node it is a progenitor of have had
                      ! any progenitor: prune every progenitor of the parent, leaving it with none. Retaining the siblings here
                      ! would instead make one of them the de facto primary progenitor while it still carries the virial orbit
                      ! assigned to it as a secondary progenitor - an orbit which is then carried up the branch by successive
                      ! node promotions until it meets a parent holding an orbit of its own.
                      nodeParent => node%parent
                      nodeWork   => nodeParent%firstChild
                      do while (associated(nodeWork))
                         nodeNext => nodeWork%sibling
                         call Merger_Tree_Prune_Clean_Branch(nodeWork)
                         call nodeWork%destroyBranch()
                         deallocate(nodeWork)
                         nodeWork => nodeNext
                      end do
                      nullify(nodeParent%firstChild)
                      ! The primary progenitor is the first child, so none of the progenitors just pruned had yet been visited,
                      ! and with them gone the parent is the next node in the walk. Move the walker (whose node has been
                      ! destroyed) to the parent, and examine the parent now.
                      call treeWalker%setNode(nodeParent)
                      node => nodeParent
                   else
                      ! Prune this branch once the walker has moved beyond it.
                      nodePrune => node
                      exit
                   end if
                end do
             end do
             if (associated(nodePrune)) call pruneBranch()
          end if
       end do
       ! Move to the next tree.
       currentTree => currentTree%nextTree
    end do
    ! Uniqueify nodes.
    call Merger_Tree_Prune_Uniqueify_IDs(tree)
    return

  contains

    subroutine pruneBranch()
      !!{RST
      Prune the branch rooted at ``nodePrune``.
      !!}
      implicit none

      ! Decouple from other nodes.
      call Merger_Tree_Prune_Unlink_Parent(nodePrune,nodePrune%parent,parentWillBePruned,self%preservePrimaryProgenitor)
      ! Clean the branch.
      call Merger_Tree_Prune_Clean_Branch (nodePrune                                                                   )
      ! Destroy the branch.
      call nodePrune%destroyBranch()
      deallocate(nodePrune)
      return
    end subroutine pruneBranch

  end subroutine pruneByFilterOperatePreEvolution
