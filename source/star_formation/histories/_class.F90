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
Contains a module which implements a class for computation and output of star formation histories for galaxies.
!!}

module Star_Formation_Histories
  !!{RST
  Implements a class for computation and output of star formation histories for galaxies.
  !!}
  use            :: Abundances_Structure      , only : abundances
  use            :: Galacticus_Nodes          , only : treeNode
  use            :: Galactic_Structure_Options, only : enumerationComponentTypeType
  use            :: Histories                 , only : history
  use, intrinsic :: ISO_C_Binding             , only : c_size_t
  use            :: Kind_Numbers              , only : kind_int8
  use            :: Locks                     , only : ompLock
  implicit none
  private

  ! Enumeration of possible star formation history age bin structures.
  !![
  <enumeration docformat="rst">
   <name>starFormationHistoryAges</name>
   <description>
   Used to specify distribution of age bins in star formation histories.
   </description>
   <visibility>public</visibility>
   <entry label="arbitrary"      description="Ages are arbitrary and may vary between galaxies/components/outputs."/>
   <entry label="fixedPerOutput" description="Ages are fixed per output."                                          />
   <entry label="fixed"          description="Ages are fixed globally."                                          />
  </enumeration>
  !!]

  !![
  <functionClass docformat="rst">
   <name>starFormationHistory</name>
   <descriptiveName>Star Formation Histories</descriptiveName>
   <description>
   Class providing models for recording and outputting the star formation history of galaxy components ---the star formation rate as a function of lookback time, binned by stellar age and metallicity. Implementations define how ages are discretized (fixed globally, fixed per output, or arbitrarily varying between galaxies), and provide methods to create, accumulate, and retrieve the history array. These histories are used to compute spectral energy distributions by convolving with stellar population templates, and for writing the time-resolved star formation record to output files.
   </description>
   <default>null</default>
   <method name="create" >
    <description>
    Create and initialize the star formation history object for the given node, allocating the age and metallicity bins spanning from the specified start time to the optional end time.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout), target   :: node</argument>
    <argument>type            (history ), intent(inout)           :: historyStarFormation</argument>
    <argument>double precision          , intent(in   )           :: timeBegin</argument>
    <argument>double precision          , intent(in   ), optional :: timeEnd</argument>
   </method>
   <method name="scales" >
    <description>
    Set ODE solver absolute scales for a star formation history object.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>type            (history   ), intent(inout) :: historyStarFormation</argument>
    <argument>type            (treeNode  ), intent(inout) :: node</argument>
    <argument>double precision            , intent(in   ) :: massStellar, massGas</argument>
    <argument>type            (abundances), intent(in   ) :: abundancesStellar</argument>
   </method>
   <method name="rate" >
    <description>
    Record the instantaneous rate of star formation in the history object for the given node, accumulating the stellar mass formed at the current time step into the appropriate age and metallicity bins.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>type            (treeNode  ), intent(inout) :: node</argument>
    <argument>type            (history   ), intent(inout) :: historyStarFormation</argument>
    <argument>type            (abundances), intent(in   ) :: abundancesFuel</argument>
    <argument>double precision            , intent(in   ) :: rateStarFormation</argument>
   </method>
   <method name="metallicityBoundaries" >
    <description>
    Return a (zero-indexed) array of metallicity boundaries for this history.
    </description>
    <type>double precision, allocatable, dimension(:)</type>
    <pass>yes</pass>
   </method>
   <method name="times" >
    <description>
    Return an array of times for this history *if* the tabulation in time is static per output.
    </description>
    <type>double precision, allocatable, dimension(:)</type>
    <pass>yes</pass>
    <modules>Error</modules>
    <argument>type            (treeNode), intent(inout), optional :: node                </argument>
    <argument>integer         (c_size_t), intent(in   ), optional :: indexOutput         </argument>
    <argument>type            (history ), intent(in   ), optional :: starFormationHistory</argument>
    <argument>logical                   , intent(in   ), optional :: allowTruncation     </argument>
    <argument>double precision          , intent(  out), optional :: timeStart           </argument>
    <code>
      !$GLC attributes unused :: allowTruncation
      if (     present(node).and.     present(indexOutput         )) call Error_Report('only one of `node` and `indexOutput` may be provided'        //{introspection:location})
      if (.not.present(node).and..not.present(indexOutput         )) call Error_Report('one of `node` and `indexOutput` must be provided'            //{introspection:location})
      if (     present(node).and..not.present(starFormationHistory)) call Error_Report('`node` requires that `starFormationHistory` must be provided'//{introspection:location})
      if (present(indexOutput)) then
        allocate(starFormationHistoryTimes(0))
        call Error_Report('times are not static'//{introspection:location})
      else if (present(node)) then
        allocate(starFormationHistoryTimes(size(starFormationHistory%time)))
        starFormationHistoryTimes=starFormationHistory%time
      end if
      if (present(timeStart)) timeStart=0.0d0
    </code>
   </method>
   <method name="timeNext">
     <description>
     Return the next time at which the star formation history bin structure changes for the given node, indicating when the history must be updated or extended to cover the next time interval.
     </description>
     <type>double precision</type>
     <pass>yes</pass>
     <modules>Galacticus_Nodes Arrays_Search</modules>
     <argument>type(treeNode), intent(inout) :: node                </argument>
     <argument>type(history ), intent(in   ) :: starFormationHistory</argument>
     <code>
       class  (nodeComponentBasic), pointer :: basic
       integer(c_size_t          )          :: i
       basic                        => node%basic()
       i                            =  searchArray(starFormationHistory%time,basic%time())
       starFormationHistoryTimeNext =  starFormationHistory%time(i+1)
     </code>
   </method>
   <method name="masses" >
    <description>
    Return a 2D array (indexed by age bin and metallicity bin) of stellar masses formed for the given node's star formation history, representing the cumulative stellar mass in each age-metallicity cell.
    </description>
    <type>double precision, allocatable, dimension(:,:)</type>
    <pass>yes</pass>
    <argument>type   (treeNode), intent(inout)           :: node                </argument>
    <argument>type   (history ), intent(in   )           :: starFormationHistory</argument>
    <argument>logical          , intent(in   ), optional :: allowTruncation     </argument>
    <code>
      !$GLC attributes unused :: allowTruncation
      allocate(starFormationHistoryMasses(size(starFormationHistory%data,dim=1),size(starFormationHistory%data,dim=2)))
      starFormationHistoryMasses=starFormationHistory%data
    </code>
   </method>
   <method name="tracksAlphaToIron" >
    <description>
    Return true if this class tracks the :math:`[\alpha/\mathrm{Fe}]` of the fuel from which stars formed, in which case the
    ``massesAlphaToIron`` method gives, for each bin of the history, the sum over the stars formed in it of their mass times
    their :math:`[\alpha/\mathrm{Fe}]`.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
     !$GLC attributes unused :: self
     starFormationHistoryTracksAlphaToIron=.false.
    </code>
   </method>
   <method name="massesAlphaToIron" >
    <description>
    Return a 2D array (indexed by age bin and metallicity bin, as for ``masses``) of the sum, over the stars formed in each bin,
    of their mass times the :math:`[\alpha/\mathrm{Fe}]` (in dex) of the fuel from which they formed. Dividing by the mass in
    the bin gives its mass-weighted mean :math:`[\alpha/\mathrm{Fe}]`. Available only if ``tracksAlphaToIron`` returns true.
    </description>
    <type>double precision, allocatable, dimension(:,:)</type>
    <pass>yes</pass>
    <modules>Error</modules>
    <argument>type   (treeNode), intent(inout)           :: node                </argument>
    <argument>type   (history ), intent(in   )           :: starFormationHistory</argument>
    <argument>logical          , intent(in   ), optional :: allowTruncation     </argument>
    <code>
      !$GLC attributes unused :: self, node, starFormationHistory, allowTruncation
      allocate(starFormationHistoryMassesAlphaToIron(0,0))
      call Error_Report('this class does not track [α/Fe]'//{introspection:location})
    </code>
   </method>
   <method name="ageDistribution" >
    <description>
    Return an enumeration member indicating what may be assumed about the distribution of ages in the star formation histories.
    </description>
    <type>type(enumerationStarFormationHistoryAgesType)</type>
    <pass>yes</pass>
    <code>
     !$GLC attributes unused :: self
     starFormationHistoryAgeDistribution=starFormationHistoryAgesArbitrary
    </code>
   </method>
   <method name="reconstruct">
    <description>
    Reconstruct the star formation history, ``historyStarFormation``, of a component of ``node`` from the ``times`` and ``masses``
    (indexed by time, then metallicity) which were previously output for it---the inverse of the ``times`` and ``masses``
    methods. Any state that the class keeps in ``node`` and needs in order to interpret the history is also restored. This is
    used when postprocessing galaxies read back from a Galacticus output file. If no star formation history was output for the
    component (``times`` has zero size) the history is left uncreated. If the class tracks :math:`[\alpha/\mathrm{Fe}]`,
    ``massesAlphaToIron`` (indexed as ``masses``) gives the sums of mass times :math:`[\alpha/\mathrm{Fe}]` which were output
    with the history (see ``massesAlphaToIron``).
    </description>
    <type>void</type>
    <pass>yes</pass>
    <modules>Error</modules>
    <argument>type            (treeNode), intent(inout), target                   :: node                </argument>
    <argument>type            (history ), intent(inout)                           :: historyStarFormation</argument>
    <argument>double precision          , intent(in   ), dimension(:  )           :: times               </argument>
    <argument>double precision          , intent(in   ), dimension(:,:)           :: masses              </argument>
    <argument>double precision          , intent(in   ), dimension(:,:), optional :: massesAlphaToIron   </argument>
    <code>
     !$GLC attributes unused :: self, node, historyStarFormation, times, masses, massesAlphaToIron
     call Error_Report('reconstruction of star formation histories from output is not supported by this class'//{introspection:location})
    </code>
   </method>
   <method name="update">
     <description>
     Update the star formation history after an output time is reached.
     </description>
     <type>void</type>
     <pass>yes</pass>
     <argument>type   (treeNode), intent(inout), target :: node                </argument>
     <argument>integer(c_size_t), intent(in   )         :: indexOutput         </argument>
     <argument>type   (history ), intent(inout)         :: historyStarFormation</argument>
     <code>
       !$GLC attributes unused :: self, node, indexOutput, historyStarFormation
     </code>
   </method>
   <method name="rangeIsSufficient">
     <description>
     Return true if the star formation history spans a sufficient range of times.
     </description>
     <type>logical</type>
     <pass>yes</pass>
     <argument>type(history), intent(in   ) :: starFormationHistory, rangeHistory</argument>
     <code>
       !$GLC attributes unused :: self, starFormationHistory, rangeHistory
       starFormationHistoryRangeIsSufficient=.true.
     </code>
   </method>
   <method name="extend">
     <description>
     Extend a star formation history to span a sufficient range of times.
     </description>
     <type>void</type>
     <pass>yes</pass>
     <modules>Error</modules>
     <argument>type            (history), intent(inout)               :: starFormationHistory</argument>
     <argument>double precision         , intent(in   ), dimension(:) :: times               </argument>
     <code>
       !$GLC attributes unused :: self, starFormationHistory, times
       call Error_Report("unexpected attempt to extend star formation history"//{introspection:location})
     </code>
   </method>
   <method name="move">
     <description>
     Move (transfer and reset) the star formation history from one node into another, incrementing the destination history with the source data and then resetting the source to zero, as needed during galaxy mergers.
     </description>
     <type>void</type>
     <pass>yes</pass>
     <modules>Error</modules>
     <argument>type(treeNode), intent(inout) :: node1                , node2                </argument>
     <argument>type(history ), intent(inout) :: starFormationHistory1, starFormationHistory2</argument>
     <code>
       !$GLC attributes unused :: self, node1, node2
       call starFormationHistory1%increment(starFormationHistory2,autoExtend=.true.)
       call starFormationHistory2%reset    (                                       )
     </code>
   </method>
  </functionClass>
  !!]

end module Star_Formation_Histories
