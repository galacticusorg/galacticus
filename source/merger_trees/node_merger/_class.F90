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

!+    Contributions to this file made by: Andrew Benson, Claude.

!!{RST
Contains a module which provides a class that implements processing of mergers between nodes.
!!}

module Merger_Trees_Merge_Node
  !!{RST
  Provides a class that implements processing of mergers between nodes.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  private

  !![
  <functionClass docformat="rst">
   <name>mergerTreeNodeMerger</name>
   <descriptiveName>Merger Tree Node Merger Processing</descriptiveName>
   <description>
   Class providing models for restructuring the merger tree when a non-primary progenitor node reaches the time of its parent and
   so becomes a satellite. The node is removed from its parent's children and attached to its new host as a satellite;
   implementations differ in how they treat any satellites the node already has (e.g. single-level vs. multi-level hierarchy). No
   mass, metals or other properties are transferred, and no node is destroyed: the subsequent evolution and eventual merging of
   the satellite are handled elsewhere.
   </description>
   <default>singleLevelHierarchy</default>
   <method name="process" >
    <description>
    Make ``node`` a satellite of its parent node, restructuring the tree as required.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>type(treeNode), intent(inout), target :: node</argument>
   </method>
  </functionClass>
  !!]

end module Merger_Trees_Merge_Node
