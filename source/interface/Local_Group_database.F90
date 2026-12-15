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
Contains a module which interfaces with the Local Group database.
!!}

module Interface_Local_Group_DB
  !!{RST
  Interfaces with the Local Group database.
  !!}
  use :: FoX_DOM         , only : node
  use :: IO_XML          , only : xmlNodeList
  use :: Resource_Manager, only : resourceManager
  private
  public  :: localGroupDB, vector3D

  !![
  <generic identifier="Type">
   <instance label="Double" intrinsic="double precision"                />
   <instance label="VarStr" intrinsic="type            (varying_string)"/>
   <instance label="Vector" intrinsic="type            (vector3D      )"/>
  </generic>
  !!]

  !![
  <enumeration docformat="rst">
   <name>comparison</name>
   <description>
   Enumeration of comparison operators used when filtering Local Group database entries by property value: ``equals``, ``greaterThan``, and ``lessThan``.
   </description>
   <visibility>public</visibility>
   <entry label="equals"     />
   <entry label="greaterThan"/>
   <entry label="lessThan"   />
  </enumeration>
  !!]

  !![
  <enumeration docformat="rst">
   <name>setOperator</name>
   <description>
   Enumeration of set operators for combining Local Group database selections: ``intersection`` retains only common members, ``union`` combines all members, and ``relativeComplement`` removes members of one set from another.
   </description>
   <visibility>public</visibility>
   <entry label="intersection"/>
   <entry label="union"/>
   <entry label="relativeComplement"/>
  </enumeration>
  !!]

  !![
  <enumeration docformat="rst">
   <name>attribute</name>
   <description>
   Enumeration of attribute types stored in the Local Group database for each property: ``value`` holds the measured quantity, ``uncertainty`` holds its associated measurement uncertainty, and ``limitUpper`` and ``limitLower`` hold upper and lower limits on the quantity (for properties which were not measured, but only limited).
   </description>
   <visibility>public</visibility>
   <entry label="value"      />
   <entry label="uncertainty"/>
   <entry label="limitUpper" />
   <entry label="limitLower" />
  </enumeration>
  !!]

  type :: vector3D
     !!{RST
     Vector type.
     !!}
     double precision, dimension(3) :: x
   contains
     !![
     <methods docformat="rst">
      <method method="operator(==)"   description="Test equality of two 3D vectors."         />
      <method method="operator(&lt;)" description="Less than operator for two 3D vectors."   />
      <method method="operator(&gt;)" description="Greater than operator for two 3D vectors."/>
     </methods>
     !!]
     procedure ::                 vector3DEquals
     procedure ::                 vector3DComparisonUnimplemented
     generic   :: operator(==) => vector3DEquals
     generic   :: operator(<)  => vector3DComparisonUnimplemented
     generic   :: operator(>)  => vector3DComparisonUnimplemented
  end type vector3D

  type :: documentWrapper
     !!{RST
     Wrapper class for managing XML documents.
     !!}
     private
     type(node), pointer :: document => null()
   contains
     final :: documentWrapperDestructor
  end type documentWrapper
  
  type :: localGroupDB
     !!{RST
     Local Group database class.
     !!}
     private
     type   (documentWrapper), pointer                   :: database        => null()
     type   (xmlNodeList    ), allocatable, dimension(:) :: galaxies
     logical                 , allocatable, dimension(:) :: selected
     type   (resourceManager)                            :: databaseManager
   contains
     !![
     <methods docformat="rst">
       <method method="getProperty" description="Return an array of values of the named property for the current selection."                                                                                                                                                    />
       <method method="massStellarLightV" description="Return stellar masses for the current selection, estimated from the V-band absolute magnitude under a mass-to-light ratio of 1 (in Solar units) where that magnitude is available, or the listed stellar mass otherwise."/>
       <method method="select"      description="Select all galaxies in the current selection where the named property has the given value."                                                                                                                                    />
       <method method="selectAll"   description="Select all galaxies in the database."                                                                                                                                                                                          />
       <method method="update"      description="Update the database."                                                                                                                                                                                                          />
     </methods>
     !!]
     procedure :: getProperty{Type¦label} => localGroupDBGetProperty{Type¦label}
     generic   :: getProperty             => getProperty{Type¦label}
     procedure :: select{Type¦label}      => localGroupDBSelect{Type¦label}
     generic   :: select                  => select{Type¦label}
     procedure :: massStellarLightV       => localGroupDBMassStellarLightV
     procedure :: selectAll               => localGroupDBSelectAll
     procedure :: update                  => localGroupDBUpdate
  end type localGroupDB

  interface localGroupDB
     !!{RST
     Constructors for the Local Group database class.
     !!}
     module procedure localGroupDBConstructorInternal
  end interface localGroupDB

contains

  function localGroupDBConstructorInternal() result(self)
    !!{RST
    Constructor for the Local Group database class.
    !!}
    use :: Input_Paths       , only : inputPath                   , pathTypeDataStatic
    use :: IO_XML            , only : XML_Get_Elements_By_Tag_Name, XML_Get_First_Element_By_Tag_Name, XML_Parse
    use :: ISO_Varying_String, only : char                        , varying_string                   , operator(//)
    implicit none
    type (localGroupDB  )          :: self
    type (varying_string)          :: fileName
    class(*             ), pointer :: dummyPointer_

    fileName=inputPath(pathTypeDataStatic)//"observations/localGroup/localGroupSatellites.xml"
    allocate(self%database)
    !$omp critical (FoX_DOM_Access)
    self%database%document => XML_Parse(char(fileName))
    call XML_Get_Elements_By_Tag_Name(XML_Get_First_Element_By_Tag_Name(self%database%document,'galaxies'),'galaxy',self%galaxies)
    !$omp end critical (FoX_DOM_Access)
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    dummyPointer_ => self%database
    self%databaseManager=resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    allocate(self%selected(0:size(self%galaxies)-1))
    self%selected=.false.
    return
  end function localGroupDBConstructorInternal

  subroutine documentWrapperDestructor(self)
    !!{RST
    Destroy a ``documentWrapper`` object.
    !!}
    use :: FoX_DOM, only : destroy
    implicit none
    type(documentWrapper), intent(inout) :: self
    
    if (associated(self%document)) then
       !$omp critical (FoX_DOM_Access)
       call destroy(self%document)
       !$omp end critical (FoX_DOM_Access)
    end if
    return
  end subroutine documentWrapperDestructor

  subroutine localGroupDBGetProperty{Type¦label}(self,name,property,isPresent,attribute)
    !!{RST
    Get a named text property from the Local Group database. For ``attribute=attributeUncertainty``, a property with only
    asymmetric uncertainties (``uncertaintyLow`` and ``uncertaintyHigh``) is given the mean of the two. For
    ``attribute=attributeLimitUpper`` (``attributeLimitLower``) the value of an upper (lower) ``limit`` element of the property is
    returned. If the property has several such limits (e.g. at different confidence levels) the least restrictive is returned, i.e.
    the largest upper limit or the smallest lower limit. Note that a limit is not a ``value``: a property which is only limited is
    not present for ``attribute=attributeValue``.
    !!}
    use                      :: FoX_DOM           , only : getAttributeNode            , getTextContent , hasAttribute, setAttribute, &
         &                                                 extractDataContent
    use                      :: Error             , only : Error_Report
    use                      :: IO_XML            , only : XML_Get_Elements_By_Tag_Name
    {Type¦match¦^VarStr$¦use :: ISO_Varying_String, only : varying_string              , assignment(=)¦}
    implicit none
    class           (localGroupDB            ), intent(inout)                                      :: self
    character       (len=*                   ), intent(in   )                                      :: name
    {Type¦intrinsic}                          , intent(inout), allocatable, dimension(:)           :: property
    logical                                   , intent(inout), allocatable, dimension(:), optional :: isPresent
    type            (enumerationAttributeType), intent(in   )                           , optional :: attribute
    type            (node                    )               , pointer                             :: galaxy          , propertyElement, &
         &                                                                                            attributeNode   , limitElement
    type            (xmlNodeList             )               , allocatable, dimension(:)           :: properties
    integer                                                                                        :: i               , countGalaxies
    logical                                                                                        :: propertyFound
    double precision                                                                               :: uncertaintyLower, uncertaintyUpper, &
         &                                                                                            uncertainty
    character       (len=64                  )                                                     :: textContent
    !![
    <optionalArgument name="attribute" defaultsTo="attributeValue" />
    !!]
    
    ! Iterate over galaxies to count how many have this property.
    countGalaxies=0
    do i=0,size(self%galaxies)-1
       if (.not.self%selected(i)) cycle
       galaxy => self%galaxies(i)%element
       if (present(isPresent)) then
          countGalaxies=countGalaxies+1
       else if (attribute_ == attributeValue .and. hasAttribute(galaxy,name)) then
          countGalaxies=countGalaxies+1
       else
          call XML_Get_Elements_By_Tag_Name(galaxy,name,properties)
          if      (size(properties) > 1) then
             call Error_Report('galaxy has multiple entries for named property'//{introspection:location})
          else if (size(properties) == 1) then
             propertyElement => properties(0)%element
             if     (                                                                                                                                                 &
                  &   (attribute_ == attributeValue       .and. hasAttribute(propertyElement,'value'         )                                                      ) &
                  &  .or.                                                                                                                                             &
                  &   (attribute_ == attributeUncertainty .and. hasAttribute(propertyElement,'uncertainty'   )                                                      ) &
                  &  .or.                                                                                                                                             &
                  &   (attribute_ == attributeUncertainty .and. hasAttribute(propertyElement,'uncertaintyLow') .and. hasAttribute(propertyElement,'uncertaintyHigh')) &
                  &  .or.                                                                                                                                             &
                  &   (attribute_ == attributeLimitUpper  .and. associated(localGroupDBLimitElement(propertyElement,'upper'))                                       ) &
                  &  .or.                                                                                                                                             &
                  &   (attribute_ == attributeLimitLower  .and. associated(localGroupDBLimitElement(propertyElement,'lower'))                                       ) &
                  & ) then
                countGalaxies=countGalaxies+1
             end if
          end if
       end if
    end do
    allocate(property(countGalaxies))
    if (present(isPresent)) then
       allocate(isPresent(countGalaxies))
       isPresent=.true.
    end if
    ! Populate the array.
    countGalaxies=0
    do i=0,size(self%galaxies)-1
       if (.not.self%selected(i)) cycle
       countGalaxies =  countGalaxies+1
       propertyFound =  .false.
       galaxy        => self%galaxies(i)%element
       if (attribute_ == attributeValue .and. hasAttribute(galaxy,name)) then
          propertyFound =  .true.
          attributeNode => getAttributeNode(galaxy,name)
       else
          call XML_Get_Elements_By_Tag_Name(galaxy,name,properties)
          if (size(properties) == 1) then
             propertyElement => properties(0)%element
             if     (                                                           &
                  &        attribute_ == attributeUncertainty                   &
                  &  .and. .not.hasAttribute(propertyElement,'uncertainty'    ) &
                  &  .and.      hasAttribute(propertyElement,'uncertaintyLow' ) &
                  &  .and.      hasAttribute(propertyElement,'uncertaintyHigh') &
                  & ) then
                ! Only asymmetric uncertainties are given. Use their mean as the uncertainty, and store it in the element so that
                ! it is computed only once.
                attributeNode => getAttributeNode(propertyElement,'uncertaintyLow' )
                call extractDataContent(attributeNode,uncertaintyLower)
                attributeNode => getAttributeNode(propertyElement,'uncertaintyHigh')
                call extractDataContent(attributeNode,uncertaintyUpper)
                uncertainty=0.5d0*(uncertaintyLower+uncertaintyUpper)
                write (textContent,'(e24.16)') uncertainty
                call setAttribute(propertyElement,"uncertainty",trim(adjustl(textContent)))
             end if
             if     (                                                                                        &
                  &   (attribute_ == attributeValue       .and. hasAttribute(propertyElement,'value'      )) &
                  &  .or.                                                                                    &
                  &   (attribute_ == attributeUncertainty .and. hasAttribute(propertyElement,'uncertainty')) &
                  & ) then
                propertyFound=.true.
                if       (attribute_ == attributeValue     ) then
                   attributeNode => getAttributeNode(propertyElement,'value'      )
                else  if (attribute_ == attributeUncertainty) then
                   attributeNode => getAttributeNode(propertyElement,'uncertainty')
                end if
             else if (attribute_ == attributeLimitUpper .or. attribute_ == attributeLimitLower) then
                if (attribute_ == attributeLimitUpper) then
                   limitElement => localGroupDBLimitElement(propertyElement,'upper')
                else
                   limitElement => localGroupDBLimitElement(propertyElement,'lower')
                end if
                if (associated(limitElement)) then
                   propertyFound =  .true.
                   attributeNode => getAttributeNode(limitElement,'value')
                end if
             end if
          end if
       end if
       if (propertyFound) then
          {Type¦match¦^Double$¦call extractDataContent(attributeNode,property(countGalaxies))¦}
          {Type¦match¦^Vector¦call extractDataContent(attributeNode,property(countGalaxies)%x)¦}
          {Type¦match¦^VarStr$¦property(countGalaxies)=getTextContent(attributeNode)¦}
       else
          if (present(isPresent)) then
             isPresent(countGalaxies)=.false.
             {Type¦match¦^Double$¦property(countGalaxies)=0.0d0¦}
             {Type¦match¦^Vector¦property(countGalaxies)%x=0.0d0¦}
             {Type¦match¦^VarStr$¦property(countGalaxies)='not present'¦}
          else
             attributeNode => getAttributeNode(galaxy,'name')
             call Error_Report('property "'//name//'" is not present in galaxy "'//getTextContent(attributeNode)//'"'//{introspection:location})
          end if
       end if       
    end do
    return
  end subroutine localGroupDBGetProperty{Type¦label}

  subroutine localGroupDBMassStellarLightV(self,massesStellar,isPresent)
    !!{RST
    Return stellar masses for the current selection, estimated from the :math:`V`-band absolute magnitude, :math:`M_V`, under a
    mass-to-light ratio of 1 (in Solar units), :math:`M_\star = 10^{-0.4(M_V-M_{\odot,V})}\,\mathrm{M}_\odot`. Most stellar masses
    listed in the database were estimated in this way, but some were estimated under other assumptions (a different mass-to-light
    ratio, or synthetic photometry). Estimating all masses from :math:`M_V` places them on a single, consistent convention. Where
    no :math:`V`-band absolute magnitude is available the listed stellar mass is returned.
    !!}
    use :: Numerical_Constants_Astronomical, only : magnitudeAbsoluteSolarV
    implicit none
    class           (localGroupDB), intent(inout)                            :: self
    double precision              , intent(inout), dimension(:), allocatable :: massesStellar
    logical                       , intent(inout), dimension(:), allocatable :: isPresent
    double precision                             , dimension(:), allocatable :: magnitudesAbsoluteV
    logical                                      , dimension(:), allocatable :: isPresentMagnitudes

    call self%getProperty('massStellar'       ,massesStellar      ,isPresent          )
    call self%getProperty('magnitudeAbsoluteV',magnitudesAbsoluteV,isPresentMagnitudes)
    where (isPresentMagnitudes)
       massesStellar=10.0d0**(-0.4d0*(magnitudesAbsoluteV-magnitudeAbsoluteSolarV))
       isPresent    =.true.
    end where
    return
  end subroutine localGroupDBMassStellarLightV

  function localGroupDBLimitElement(propertyElement,limitType) result(limitElement)
    !!{RST
    Return the ``limit`` element of the given ``limitType`` (``upper`` or ``lower``) of a property element, or a null pointer if
    there is none. If there are several, the least restrictive (the largest upper limit, or the smallest lower limit) is returned.
    !!}
    use :: FoX_DOM, only : getAttributeNode            , getAttribute, extractDataContent, hasAttribute
    use :: IO_XML , only : XML_Get_Elements_By_Tag_Name
    implicit none
    type            (node       ), pointer                     :: limitElement
    type            (node       ), intent(in   ), pointer      :: propertyElement
    character       (len=*      ), intent(in   )               :: limitType
    type            (node       )               , pointer      :: limitElementCurrent, attributeNode
    type            (xmlNodeList), allocatable  , dimension(:) :: limits
    integer                                                    :: i
    double precision                                           :: limitValue         , limitValueCurrent

    limitElement => null()
    call XML_Get_Elements_By_Tag_Name(propertyElement,'limit',limits)
    do i=0,size(limits)-1
       limitElementCurrent => limits(i)%element
       if (.not.hasAttribute(limitElementCurrent,'type')             ) cycle
       if (     getAttribute(limitElementCurrent,'type') /= limitType) cycle
       attributeNode => getAttributeNode(limitElementCurrent,'value')
       call extractDataContent(attributeNode,limitValueCurrent)
       if     (                                                             &
            &    .not.associated(limitElement)                              &
            &  .or.                                                         &
            &   (limitType == 'upper' .and. limitValueCurrent > limitValue) &
            &  .or.                                                         &
            &   (limitType == 'lower' .and. limitValueCurrent < limitValue) &
            & ) then
          limitElement => limitElementCurrent
          limitValue   =  limitValueCurrent
       end if
    end do
    return
  end function localGroupDBLimitElement

  subroutine localGroupDBSelectAll(self)
    !!{RST
    Select all galaxies in the database.
    !!}
    implicit none
    class(localGroupDB), intent(inout) :: self

    self%selected=.true.
    return
  end subroutine localGroupDBSelectAll

  subroutine localGroupDBSelect{Type¦label}(self,name,value,comparison,setOperator,propertyRequired)
    !!{RST
    Impose a selection on the database.

    By default it is an error for any galaxy in the current selection to lack the named property. Setting
    ``propertyRequired=.false.`` instead treats such galaxies as failing the comparison, which is useful for properties---such
    as membership of a survey census---which are, by their nature, present for only a subset of galaxies.
    !!}
    use                      :: FoX_DOM           , only : getAttributeNode, getTextContent
    use                      :: Error             , only : Error_Report
    use                      :: ISO_Varying_String, only : varying_string
    {Type¦match¦^VarStr$¦use :: ISO_Varying_String, only : operator(<)     , operator(>)   , operator(==)¦}
    implicit none
    class           (localGroupDB              ), intent(inout)               :: self
    character       (len=*                     ), intent(in   )               :: name
    {Type¦intrinsic}                            , intent(in)                  :: value
    type            (enumerationComparisonType ), intent(in   )               :: comparison
    type            (enumerationSetOperatorType), intent(in   )               :: setOperator
    logical                                     , intent(in   ), optional     :: propertyRequired
    {Type¦intrinsic}                            , allocatable  , dimension(:) :: values
    logical                                     , allocatable  , dimension(:) :: selectedCurrent , isPresent
    type            (node                      )               , pointer      :: galaxy          , attribute
    integer                                                                   :: i
    logical                                                                   :: comparisonResult
    !![
    <optionalArgument name="propertyRequired" defaultsTo=".true."/>
    !!]

    allocate(selectedCurrent(0:size(self%galaxies)-1))
    selectedCurrent=self%selected
    self%selected=.true.
    call self%getProperty(name,values,isPresent)
    do i=0,size(self%galaxies)-1
       if (.not.selectedCurrent(i) .and. (setOperator == setOperatorIntersection .or.  setOperator == setOperatorRelativeComplement)) cycle
       if (isPresent(i+1)) then
          select case (comparison%ID)
          case (comparisonEquals     %ID)
             comparisonResult=values(i+1) == value
          case (comparisonLessThan   %ID)
             comparisonResult=values(i+1) <  value
          case (comparisonGreaterThan%ID)
             comparisonResult=values(i+1) >  value
          case default
             comparisonResult=.false.
             call Error_Report('unknown comparison operator'//{introspection:location})
          end select
       else if (propertyRequired_) then
          comparisonResult =  .false.
          galaxy           => self%galaxies(i)%element
          attribute        => getAttributeNode(galaxy,'name')
          call Error_Report('property "'//name//'" is not present in selected galaxy "'//getTextContent(attribute)//'"'//{introspection:location})
       else
          ! Galaxies which lack the property are treated as failing the comparison.
          comparisonResult=.false.
       end if
       select case (setOperator%ID)
       case (setOperatorIntersection      %ID)
          selectedCurrent(i)=selectedCurrent(i) .and.      comparisonResult
       case (setOperatorUnion             %ID)
          selectedCurrent(i)=selectedCurrent(i) .or.       comparisonResult
       case (setOperatorRelativeComplement%ID)
          selectedCurrent(i)=selectedCurrent(i) .and. .not.comparisonResult
       case default
          call Error_Report('unknown set operator'//{introspection:location})
       end select
    end do
    self%selected=selectedCurrent
    return
  end subroutine localGroupDBSelect{Type¦label}

  subroutine localGroupDBUpdate(self)
    !!{RST
    Update the database.
    !!}
    use :: FoX_DOM                         , only : createElementNS             , setAttribute       , getAttributeNode  , getNamespaceURI, &
         &                                          getTextContent              , hasAttribute       , extractDataContent
    use :: Error                           , only : Error_Report
    use :: Input_Paths                     , only : inputPath                   , pathTypeDataStatic
    use :: IO_XML                          , only : XML_Get_Elements_By_Tag_Name
    use :: ISO_Varying_String              , only : operator(//)                , operator(/=)       , varying_string    , assignment(=)
    use :: Numerical_Constants_Astronomical, only : arcminutesToDegrees         , arcsecondsToDegrees, degreesToRadians  , hoursToDegrees , &
          &                                         minutesToDegrees            , secondsToDegrees
    implicit none
    class           (localGroupDB  ), intent(inout)             :: self
    type            (node          ), pointer                   :: galaxy                        , attribute                       , newNode
    type            (xmlNodeList   ), dimension(:), allocatable :: propertyList1                 , propertyList2                   , propertyList3                   , propertyList4
    character       (len=32        ), dimension(4)              :: uncertainties
    double precision                , dimension(3)              :: positionMilkyWay              , positionM31                     , position                        , uncertaintyPosition  , &
         &                                                         uncertaintyPositionMilkyWay   , uncertaintyPositionM31
    integer                                                     :: i                             , j                               , indexMilkyWay                   , indexM31
    logical                                                     :: hasSexagesimal                , hasDecimal                      , hasHeliocentric                 , hasModulus           , &
         &                                                         hasDistance                   , hasDeclination                  , hasRightAscension               , hasPosition
    double precision                                            :: declinationSexagesimalDegrees , declinationSexagesimalArcMinutes, declinationSexagesimalArcSeconds, declinationDecimal   , &
         &                                                         rightAscensionSexagesimalHours, rightAscensionSexagesimalMinutes, rightAscensionSexagesimalSeconds, rightAscensionDecimal, &
         &                                                         distanceHeliocentric          , distanceModulus                 , uncertainty1                    , uncertainty2         , &
         &                                                         positionHeliocentricX         , positionHeliocentricY           , positionHeliocentricZ           , distance
    character       (len=64        )                            :: textContent
    type            (varying_string), dimension(:), allocatable :: additions

    ! Initialize the record of elements added to each galaxy.
    allocate(additions(0:size(self%galaxies)-1))
    additions=''
    ! Set names of uncertainties.
    uncertainties(1)='uncertainty'
    uncertainties(2)='uncertaintyLow'
    uncertainties(3)='uncertaintyHigh'
    uncertainties(4)='uncertaintySystematic'
    ! Identify Milky Way and M31.
    indexMilkyWay=-huge(0)
    indexM31     =-huge(0)
    do i=0,size(self%galaxies)-1
       galaxy    => self%galaxies(i)%element
       attribute => getAttributeNode(galaxy,'name')
       if (getTextContent(attribute) == "The Galaxy") indexMilkyWay=i
       if (getTextContent(attribute) == "Andromeda" ) indexM31     =i
    end do
    if (indexMilkyWay < 0) call Error_Report('unable to find Milky Way in the database'//{introspection:location})
    if (indexM31      < 0) call Error_Report('unable to find M31 in the database'      //{introspection:location})
    ! Iterate over galaxies.
    do i=0,size(self%galaxies)-1
       galaxy => self%galaxies(i)%element
       ! Look for declinations.
       call XML_Get_Elements_By_Tag_Name(galaxy,'declinationSexagesimal',propertyList1)
       hasSexagesimal=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'declinationDecimal'    ,propertyList2)
       hasDecimal    =size(propertyList2) == 1
       if (hasSexagesimal .and. .not. hasDecimal) then
          ! Convert sexagesimal declination to decimal.
          attribute => getAttributeNode(propertyList1(0)%element,'degrees'  )
          call extractDataContent(attribute,declinationSexagesimalDegrees   )
          attribute => getAttributeNode(propertyList1(0)%element,'arcminutes')
          call extractDataContent(attribute,declinationSexagesimalArcMinutes)
          attribute => getAttributeNode(propertyList1(0)%element,'arcseconds')
          call extractDataContent(attribute,declinationSexagesimalArcSeconds)
          declinationDecimal=+     declinationSexagesimalDegrees                                                       &
               &             +sign(declinationSexagesimalArcMinutes,declinationSexagesimalDegrees)*arcminutesToDegrees &
               &             +sign(declinationSexagesimalArcSeconds,declinationSexagesimalDegrees)*arcsecondsToDegrees
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'declinationDecimal')
          write (textContent,'(f16.12)') declinationDecimal
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          call localGroupDBAppend(galaxy,newNode,additions(i))
       else if (.not.hasSexagesimal .and. hasDecimal) then
          ! Convert decimal declination to sexagesimal.
          attribute => getAttributeNode(propertyList2(0)%element,'value')
          call extractDataContent(attribute,declinationDecimal)
          ! The sign of the declination is held only by the degrees, so it must be retained for declinations between 0 and -1 degrees.
          declinationSexagesimalDegrees   =sign(aint(declinationDecimal),declinationDecimal)
          declinationSexagesimalArcminutes=int((declinationDecimal-declinationSexagesimalDegrees)/arcminutesToDegrees)
          declinationSexagesimalArcseconds=    (declinationDecimal-declinationSexagesimalDegrees-declinationSexagesimalArcminutes*arcminutesToDegrees)/arcsecondsToDegrees
          declinationSexagesimalArcminutes=abs(declinationSexagesimalArcminutes)
          declinationSexagesimalArcseconds=abs(declinationSexagesimalArcseconds)
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'declinationSexagesimal')
          write (textContent,'(f16.12)') declinationSexagesimalDegrees
          call setAttribute(newNode,"degrees"   ,trim(adjustl(textContent)))
          write (textContent,'(f16.12)') declinationSexagesimalArcMinutes
          call setAttribute(newNode,"arcminutes",trim(adjustl(textContent)))
          write (textContent,'(f16.12)') declinationSexagesimalArcSeconds
          call setAttribute(newNode,"arcseconds",trim(adjustl(textContent)))
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
       ! Look for right ascensions.
       call XML_Get_Elements_By_Tag_Name(galaxy,'rightAscensionSexagesimal',propertyList1)
       hasSexagesimal=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'rightAscensionDecimal'    ,propertyList2)
       hasDecimal=size(propertyList2) == 1
       if (hasSexagesimal .and. .not. hasDecimal) then
          ! Convert sexagesimal right ascension to decimal.
          attribute => getAttributeNode(propertyList1(0)%element,'hours'  )
          call extractDataContent(attribute,rightAscensionSexagesimalHours  )
          attribute => getAttributeNode(propertyList1(0)%element,'minutes')
          call extractDataContent(attribute,rightAscensionSexagesimalMinutes)
          attribute => getAttributeNode(propertyList1(0)%element,'seconds')
          call extractDataContent(attribute,rightAscensionSexagesimalSeconds)
          rightAscensionDecimal=+rightAscensionSexagesimalHours  *hoursToDegrees   &
               &                +rightAscensionSexagesimalMinutes*minutesToDegrees &
               &                +rightAscensionSexagesimalSeconds*secondsToDegrees
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'rightAscensionDecimal')
          write (textContent,'(f16.12)') rightAscensionDecimal
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          call localGroupDBAppend(galaxy,newNode,additions(i))
       else if (.not.hasSexagesimal .and. hasDecimal) then
          ! Convert decimal right ascension to sexagesimal.
          attribute => getAttributeNode(propertyList2(0)%element,'value')
          call extractDataContent(attribute,rightAscensionDecimal)
          rightAscensionSexagesimalHours  =int( rightAscensionDecimal/hoursToDegrees                                                 )
          rightAscensionSexagesimalMinutes=int((rightAscensionDecimal-rightAscensionSexagesimalHours*hoursToDegrees)/minutesToDegrees)
          rightAscensionSexagesimalSeconds=(rightAscensionDecimal-rightAscensionSexagesimalHours*hoursToDegrees-rightAscensionSexagesimalMinutes*minutesToDegrees)/secondsToDegrees
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'rightAscensionSexagesimal')
          write (textContent,'(f16.12)') rightAscensionSexagesimalHours
          call setAttribute(newNode,"hours"  ,trim(adjustl(textContent)))
          write (textContent,'(f16.12)') rightAscensionSexagesimalMinutes
          call setAttribute(newNode,"minutes",trim(adjustl(textContent)))
          write (textContent,'(f16.12)') rightAscensionSexagesimalSeconds
          call setAttribute(newNode,"seconds",trim(adjustl(textContent)))
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
       ! Look for distances
       call XML_Get_Elements_By_Tag_Name(galaxy,'distanceHeliocentric',propertyList1)
       hasHeliocentric=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'distanceModulus'     ,propertyList2)
       hasModulus=size(propertyList2) == 1
       if (hasHeliocentric .and. .not. hasModulus) then
          ! Convert heliocentric distance to a distance modulus.
          attribute => getAttributeNode(propertyList1(0)%element,'value')
          call extractDataContent(attribute,distanceHeliocentric)
          distanceModulus=25.0d0+5.0d0*log10(distanceHeliocentric)
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'distanceModulus')
          write (textContent,'(f16.12)') distanceModulus
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          do j=1,size(uncertainties)
             if (hasAttribute(propertyList1(0)%element,trim(uncertainties(j)))) then
                attribute => getAttributeNode(propertyList1(0)%element,trim(uncertainties(j)))
                call extractDataContent(attribute,uncertainty1)
                uncertainty2=5.0d0/log(10.0d0)*uncertainty1/distanceHeliocentric
                write (textContent,'(f16.12)') uncertainty2
                call setAttribute(newNode,trim(uncertainties(j)),trim(adjustl(textContent)))
             end if
          end do
          call localGroupDBAppend(galaxy,newNode,additions(i))
       else if (.not.hasHeliocentric .and. hasModulus) then
          ! Convert distance modulus to a heliocentric distance.
          attribute => getAttributeNode(propertyList2(0)%element,'value')
          call extractDataContent(attribute,distanceModulus)
          distanceHeliocentric=10.0d0**((distanceModulus-25.0d0)/5.0d0)
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'distanceHeliocentric')
          write (textContent,'(f16.12)') distanceHeliocentric
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          do j=1,size(uncertainties)
             if (hasAttribute(propertyList2(0)%element,trim(uncertainties(j)))) then
                attribute => getAttributeNode(propertyList2(0)%element,trim(uncertainties(j)))
                call extractDataContent(attribute,uncertainty1)
                uncertainty2=distanceHeliocentric*log(10.0d0)/5.0d0*uncertainty1
                write (textContent,'(f16.12)') uncertainty2
                call setAttribute(newNode,trim(uncertainties(j)),trim(adjustl(textContent)))
             end if
          end do
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
       ! Compute Cartesian heliocentric coordinates.
       call XML_Get_Elements_By_Tag_Name(galaxy,'distanceHeliocentric'         ,propertyList1)
       hasDistance=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'rightAscensionDecimal'        ,propertyList2)
       hasRightAscension=size(propertyList2) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'declinationDecimal'           ,propertyList3)
       hasDeclination=size(propertyList3) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'positionHeliocentricCartesian',propertyList4)
       hasPosition=size(propertyList4) == 1
       if (hasDistance .and. hasRightAscension .and. hasDeclination .and. .not. hasPosition) then
          attribute => getAttributeNode(propertyList1(0)%element,'value')
          call extractDataContent(attribute,distanceHeliocentric )
          attribute => getAttributeNode(propertyList2(0)%element,'value')
          call extractDataContent(attribute,rightAscensionDecimal)
          attribute => getAttributeNode(propertyList3(0)%element,'value')
          call extractDataContent(attribute,declinationDecimal   )
          positionHeliocentricX=distanceHeliocentric*cos(declinationDecimal*degreesToRadians)*cos(rightAscensionDecimal*degreesToRadians)
          positionHeliocentricY=distanceHeliocentric*cos(declinationDecimal*degreesToRadians)*sin(rightAscensionDecimal*degreesToRadians)
          positionHeliocentricZ=distanceHeliocentric*sin(declinationDecimal*degreesToRadians)
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'positionHeliocentricCartesian')
          write (textContent,'(e16.8,1x,e16.8,1x,e16.8)') positionHeliocentricX,positionHeliocentricY,positionHeliocentricZ
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          do j=1,size(uncertainties)
             if (hasAttribute(propertyList1(0)%element,trim(uncertainties(j)))) then
                attribute => getAttributeNode(propertyList1(0)%element,trim(uncertainties(j)))
                call extractDataContent(attribute,uncertainty1)
                positionHeliocentricX=abs(uncertainty1*cos(declinationDecimal*degreesToRadians)*cos(rightAscensionDecimal*degreesToRadians))
                positionHeliocentricY=abs(uncertainty1*cos(declinationDecimal*degreesToRadians)*sin(rightAscensionDecimal*degreesToRadians))
                positionHeliocentricZ=abs(uncertainty1*sin(declinationDecimal*degreesToRadians))
                write (textContent,'(e16.8,1x,e16.8,1x,e16.8)') positionHeliocentricX,positionHeliocentricY,positionHeliocentricZ
                call setAttribute(newNode,trim(uncertainties(j)),trim(adjustl(textContent)))
             end if
          end do
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
    end do
    ! Get heliocentric Cartesian positions of Milky Way and M31.
    galaxy   => self%galaxies(indexMilkyWay)%element
    call XML_Get_Elements_By_Tag_Name(galaxy,'positionHeliocentricCartesian',propertyList1)
    attribute => getAttributeNode(propertyList1(0)%element,'value'      )
    call extractDataContent(attribute,positionMilkyWay           )
    attribute => getAttributeNode(propertyList1(0)%element,'uncertainty')
    call extractDataContent(attribute,uncertaintyPositionMilkyWay)
    galaxy  => self%galaxies(indexM31     )%element
    call XML_Get_Elements_By_Tag_Name(galaxy,'positionHeliocentricCartesian',propertyList1)
    attribute => getAttributeNode(propertyList1(0)%element,'value'      )
    call extractDataContent(attribute,positionM31)
    attribute => getAttributeNode(propertyList1(0)%element,'uncertainty')
    call extractDataContent(attribute,uncertaintyPositionM31)
    ! Compute galactocentric distances.
    do i=0,size(self%galaxies)-1
       ! Milky Way.
       galaxy => self%galaxies(i)%element
       call XML_Get_Elements_By_Tag_Name(galaxy,'positionHeliocentricCartesian',propertyList1)
       hasPosition=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'distanceMilkyWay'             ,propertyList2)
       hasDistance=size(propertyList2) == 1
       if (hasPosition .and. .not.hasDistance) then
          attribute => getAttributeNode(propertyList1(0)%element,'value')
          call extractDataContent(attribute,position)
          distance=sqrt(sum((position-positionMilkyWay)**2))
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'distanceMilkyWay')
          write (textContent,'(e16.8)') distance
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          do j=1,size(uncertainties)
             if (hasAttribute(propertyList1(0)%element,trim(uncertainties(j)))) then
                attribute => getAttributeNode(propertyList1(0)%element,trim(uncertainties(j)))
                call extractDataContent(attribute,uncertaintyPosition)
                if (distance > 0.0d0) then
                   uncertainty2=sqrt(sum((position-positionMilkyWay)**2*(uncertaintyPosition**2+uncertaintyPositionMilkyWay**2)))/distance
                else
                   uncertainty2=0.0d0
                end if
                write (textContent,'(e16.8)') uncertainty2
                call setAttribute(newNode,trim(uncertainties(j)),trim(adjustl(textContent)))
             end if
          end do
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
       ! M31.
       galaxy => self%galaxies(i)%element
       call XML_Get_Elements_By_Tag_Name(galaxy,'positionHeliocentricCartesian',propertyList1)
       hasPosition=size(propertyList1) == 1
       call XML_Get_Elements_By_Tag_Name(galaxy,'distanceM31'                  ,propertyList2)
       hasDistance=size(propertyList2) == 1
       if (hasPosition .and. .not.hasDistance) then
          attribute => getAttributeNode(propertyList1(0)%element,'value')
          call extractDataContent(attribute,position)
          distance=sqrt(sum((position-positionM31)**2))
          newNode => createElementNS(self%database%document,getNamespaceURI(self%database%document),'distanceM31')
          write (textContent,'(e16.8)') distance
          call setAttribute(newNode,"value",trim(adjustl(textContent)))
          do j=1,size(uncertainties)
             if (hasAttribute(propertyList1(0)%element,trim(uncertainties(j)))) then
                attribute => getAttributeNode(propertyList1(0)%element,trim(uncertainties(j)))
                attribute => getAttributeNode(propertyList1(0)%element,trim(uncertainties(j)))
                call extractDataContent(attribute,uncertaintyPosition)
                if (distance > 0.0d0) then
                   uncertainty2=sqrt(sum((position-positionM31)**2*(uncertaintyPosition**2+uncertaintyPositionM31**2)))/distance
                else
                   uncertainty2=0.0d0
                end if
                write (textContent,'(e16.8)') uncertainty2
                call setAttribute(newNode,trim(uncertainties(j)),trim(adjustl(textContent)))
             end if
          end do
          call localGroupDBAppend(galaxy,newNode,additions(i))
       end if
    end do
    ! Write out the updated database. Only the added elements are written: they are inserted into the text of the file, which is
    ! otherwise left unchanged. (Serializing the whole document instead reformats the hand-maintained file, and loses any
    ! non-ASCII character reference, such as the "&#246;" in "Bo&#246;tes".)
    if (any(additions /= '')) call localGroupDBInsert(inputPath(pathTypeDataStatic)//"observations/localGroup/localGroupSatellites.xml",additions)
    return
  end subroutine localGroupDBUpdate

  subroutine localGroupDBAppend(galaxy,element,addition)
    !!{RST
    Append a new ``element`` to a ``galaxy`` in the database, and append its text, a single line of XML, to ``addition``.
    !!}
    use :: FoX_DOM           , only : appendChild , getAttributes, getLength     , getName, &
         &                            getNodeName , getValue     , item          , namedNodeMap
    use :: ISO_Varying_String, only : operator(//), varying_string
    implicit none
    type   (node          ), intent(inout), pointer :: galaxy    , element
    type   (varying_string), intent(inout)          :: addition
    type   (node          )               , pointer :: attribute
    type   (namedNodeMap  )               , pointer :: attributes
    integer                                         :: i

    addition   =  addition//'<'//getNodeName(element)
    attributes => getAttributes(element)
    do i=0,getLength(attributes)-1
       attribute => item(attributes,i)
       addition=addition//' '//getName(attribute)//'="'//getValue(attribute)//'"'
    end do
    addition=addition//'/>'//char(10)
    element  => appendChild(galaxy,element)
    return
  end subroutine localGroupDBAppend

  subroutine localGroupDBInsert(fileName,additions)
    !!{RST
    Insert the text of elements added to each galaxy (``additions``, indexed by the position of the galaxy in the database) into
    the database file, each before the closing tag of its galaxy and indented by two spaces more than it. The rest of the file is
    copied unchanged. The result is written to a temporary file, which replaces the database only if the galaxies in the file
    match those in the database.
    !!}
    use :: Error             , only : Error_Report
    use :: File_Utilities    , only : File_Rename
    use :: ISO_Varying_String, only : operator(//) , operator(==), operator(/=)  , char  , &
         &                            extract      , get         , index         , len   , &
         &                            repeat       , var_str     , varying_string, verify, &
         &                            assignment(=)
    use :: String_Handling   , only : operator(//)
    implicit none
    type     (varying_string), intent(in   )                :: fileName
    type     (varying_string), intent(in   ), dimension(0:) :: additions
    type     (varying_string)                               :: line                             , remaining    , &
         &                                                     fileNameTemporary                , message
    integer                                                 :: unitIn                           , unitOut      , &
         &                                                     status                           , countGalaxies, &
         &                                                     indent                           , i
    logical                                                 :: inGalaxy
    ! Tags are assembled from pieces here, as otherwise the build system's directive parser would take them for XML.
    character(len=*         ), parameter                    :: tagGalaxyOpen    ='<galaxy'
    character(len=*         ), parameter                    :: tagGalaxyClose   ='</galaxy'//'>'

    fileNameTemporary=fileName//'.tmp'
    open(newUnit=unitIn ,file=char(fileName         ),status='old'    ,form='formatted',action='read' ,iostat=status)
    if (status /= 0) call Error_Report('unable to open "'//char(fileName         )//'" for reading'//{introspection:location})
    open(newUnit=unitOut,file=char(fileNameTemporary),status='replace',form='formatted',action='write',iostat=status)
    if (status /= 0) call Error_Report('unable to open "'//char(fileNameTemporary)//'" for writing'//{introspection:location})
    message      =''
    countGalaxies=0
    inGalaxy     =.false.
    do
       call get(unitIn,line,iostat=status)
       if (is_iostat_end(status)) exit
       if (status > 0) then
          message='failed to read the file'
          exit
       end if
       if (index(line,tagGalaxyClose) > 0) then
          if (.not.inGalaxy) then
             message='found a closing galaxy tag outside of a galaxy'
             exit
          end if
          inGalaxy=.false.
          ! Indent by two spaces more than the closing tag.
          indent   =max(verify(line,' '),1)+1
          remaining=additions(countGalaxies-1)
          do while (len(remaining) > 0)
             i=index(remaining,char(10))
             write (unitOut,'(a)') repeat(' ',indent)//char(extract(remaining,1,i-1))
             remaining=extract(remaining,i+1)
          end do
       end if
       write (unitOut,'(a)') char(line)
       if (index(line,tagGalaxyOpen//' ') > 0 .or. index(line,tagGalaxyOpen//'>') > 0) then
          if (inGalaxy) then
             message='found a galaxy within another'
             exit
          end if
          countGalaxies=countGalaxies+1
          inGalaxy     =.true.
          if (countGalaxies > size(additions)) exit
       end if
    end do
    close(unitIn)
    if (message == '' .and. (countGalaxies /= size(additions) .or. inGalaxy)) &
         & message=var_str('found ')//countGalaxies//' galaxies, but the database has '//size(additions)
    if (message /= '') then
       close(unitOut,status='delete')
       call Error_Report(                                                                                   &
            &            'unable to insert the new elements into "'//char(fileName)//'": '//char(message)// &
            &            ' - the file was not changed'                                                   // &
            &            {introspection:location}                                                           &
            &           )
    end if
    close(unitOut)
    call File_Rename(fileNameTemporary,fileName,overwrite=.true.)
    return
  end subroutine localGroupDBInsert

  logical function vector3DEquals(self,other)
    !!{RST
    Equality comparison operator for two 3D vectors.
    !!}
    implicit none
    class(vector3D), intent(in   ) :: self, other

    vector3DEquals=all(self%x == other%x)
    return
  end function vector3DEquals

  logical function vector3DComparisonUnimplemented(self,other)
    !!{RST
    Unimplemented comparison operators for 3D vectors.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class(vector3D), intent(in   ) :: self, other
    !$GLC attributes unused :: self, other

    vector3DComparisonUnimplemented=.false.
    call Error_Report('comparison operator is unimplemented'//{introspection:location})
    return
  end function vector3DComparisonUnimplemented

end module Interface_Local_Group_DB
