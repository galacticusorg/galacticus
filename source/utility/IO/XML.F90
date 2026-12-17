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
Contains a module which implements various utility functions for extracting data from XML files, including DOM tree traversal, XPath-like element lookup, data array extraction, and XInclude reference resolution.
!!}

module IO_XML
  !!{RST
  Implements various utility functions for extracting data from XML files using the FoX DOM library, including element search by tag name, array data reading, XPath-style path traversal, and recursive resolution of ``xi:include`` directives.
  !!}
  use :: FoX_dom           , only : node
  use :: ISO_Varying_String, only : varying_string
  implicit none
  private
  public :: XML_Array_Read                   , XML_Array_Read_Static         , XML_Path_Exists             , &
       &    XML_Get_First_Element_By_Tag_Name, XML_Count_Elements_By_Tag_Name, XML_Extract_Text            , &
       &    XML_Parse                        , XML_Get_Elements_By_Tag_Name  , XML_Get_Child_Elements      , &
       &    XML_Extract_Error_Message        , XML_Parse_Error_Hint          , xmlNodeList

  ! Interface for array reading functions.
  interface XML_Array_Read
     module procedure XML_Array_Read_One_Column
     module procedure XML_Array_Read_Two_Column
     module procedure XML_List_Array_Read_One_Column
  end interface XML_Array_Read
  interface XML_Array_Read_Static
     module procedure XML_Array_Read_Static_One_Column
     module procedure XML_List_Double_Array_Read_Static_One_Column
     module procedure XML_List_Integer_Array_Read_Static_One_Column
     module procedure XML_List_Character_Array_Read_Static_One_Column
  end interface XML_Array_Read_Static

  ! Interface for parsing function.
  interface XML_Parse
     module procedure XML_Parse_VarStr
     module procedure XML_Parse_Char
  end interface XML_Parse
  
  type :: xincludeNode
     !!{RST
     Type used to track a pending ``xi:include`` element while resolving XInclude references during XML parsing, storing the parent node, the include element itself, the file to be included, and an optional XPointer expression.
     !!}
     type(node          ), pointer :: nodeParent => null(), nodeXInclude => null()
     type(varying_string)          :: fileName            , xPath
  end type xincludeNode

  type :: xincludeNodeList
     !!{RST
     Type used while resolving XInclude references during XML parsing.
     !!}
     type(xmlNodeList), allocatable, dimension(:) :: nodes
  end type xincludeNodeList

  type :: xmlNodeList
     !!{RST
     Type used to provide lists of XML nodes.
     !!}
     type(node), pointer :: element => null()
  end type xmlNodeList
  
contains

  function XML_Extract_Error_Message(status,elementName,rank) result(message)
    !!{RST
    Return a message describing a non-zero status returned by the FoX ``extractDataContent`` function when reading the content of
    the XML element ``elementName``. The ``rank`` of the property being read is used to tailor the accompanying hint: rank-0
    (scalar) properties are read from a single element containing a single value, while rank-1 properties are read from a list of
    elements, one per value.

    Note that ``extractDataContent`` writes its own, uninformative, message to standard error and then stops the program unless
    it is passed an ``iostat`` argument. Callers must therefore always pass ``iostat`` and use this function to report any failure
    through ``Error_Report``, or a malformed file will terminate the run silently, with a zero exit status.
    !!}
    use :: Display           , only : displayGreen , displayReset
    use :: ISO_Varying_String, only : assignment(=), operator(//), varying_string
    implicit none
    type     (varying_string)                :: message
    integer                  , intent(in   ) :: status     , rank
    character(len=*         ), intent(in   ) :: elementName

    message="failed to parse the content of the XML element '"//trim(elementName)//"': "
    select case (status)
    case (-1)
       message=message//"too few values found"
    case (+1)
       message=message//"too many values found"
    case (+2)
       message=message//"malformed value"
    case default
       message=message//"unknown error"
    end select
    message=message//char(10)//displayGreen()//"HELP:"//displayReset()//" "
    select case (rank)
    case (0)
       message=message//"this property is a scalar, so its element must contain precisely one value, e.g."   //char(10)// &
            &           "        <"//trim(elementName)//">1.0</"//trim(elementName)//">"
    case default
       message=message//"this property is an array, and is read one value per element, so a list of elements"//char(10)// &
            &           "      must be given rather than a single element holding several values, e.g."      //char(10)// &
            &           "        <"//trim(elementName)//">1.0</"//trim(elementName)//">"                     //char(10)// &
            &           "        <"//trim(elementName)//">2.0</"//trim(elementName)//">"                     //char(10)// &
            &           "        <"//trim(elementName)//">3.0</"//trim(elementName)//">"
    end select
    return
  end function XML_Extract_Error_Message

  function XML_Extract_Text(xmlElement)
    !!{RST
    Extract the text from an XML element and return as a variable length string.
    !!}
    use :: FoX_dom           , only : getTextContent, node
    use :: ISO_Varying_String, only : assignment(=)
    implicit none
    type(varying_string)                         :: XML_Extract_Text
    type(node          ), intent(in   ), pointer :: xmlElement

    XML_Extract_Text=getTextContent(xmlElement)
    return
  end function XML_Extract_Text

  subroutine XML_Array_Read_Static_One_Column(xmlElement,arrayElementName,column1)
    !!{RST
    Read one column of data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, getElementsByTagName, node
    implicit none
    type            (node       ), intent(in   ), pointer      :: xmlElement
    character       (len=*      ), intent(in   )               :: arrayElementName
    double precision             , intent(inout), dimension(:) :: column1
    type            (node       ), pointer                     :: arrayElement
    type            (xmlNodeList), allocatable  , dimension(:) :: arrayElements
    double precision             , dimension(1)                :: dataValues
    integer                                                    :: i

    call XML_Get_Elements_By_Tag_Name(xmlElement,arrayElementName,arrayElements)
    do i=1,size(arrayElements)
       arrayElement => arrayElements(i-1)%element
       call extractDataContent(arrayElement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_Array_Read_Static_One_Column

  subroutine XML_Array_Read_One_Column(xmlElement,arrayElementName,column1)
    !!{RST
    Read one column of data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, getElementsByTagName, node
    implicit none
    type            (node       ), intent(in   ), pointer                    :: xmlElement
    character       (len=*      ), intent(in   )                             :: arrayElementName
    double precision             , intent(inout), allocatable , dimension(:) :: column1
    type            (node       ), pointer                                   :: arrayElement
    type            (xmlNodeList), allocatable  , dimension(:)               :: arrayElements
    double precision             , dimension(1)                              :: dataValues
    integer                                                                  :: i

    call XML_Get_Elements_By_Tag_Name(xmlElement,arrayElementName,arrayElements)
    if (allocated(column1)) deallocate(column1)
    allocate(column1(size(arrayElements)))
    do i=1,size(arrayElements)
       arrayElement => arrayElements(i-1)%element
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_Array_Read_One_Column

  subroutine XML_Array_Read_Two_Column(xmlElement,arrayElementName,column1,column2)
    !!{RST
    Read two columns of data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, getElementsByTagName, node
    implicit none
    type            (node       ), intent(in   ), pointer                    :: xmlElement
    character       (len=*      ), intent(in   )                             :: arrayElementName
    double precision             , intent(inout), allocatable , dimension(:) :: column1         , column2
    type            (node       ), pointer                                   :: arrayElement
    type            (xmlNodeList), allocatable  , dimension(:)               :: arrayElements
    double precision             , dimension(2)                              :: dataValues
    integer                                                                  :: i

    call XML_Get_Elements_By_Tag_Name(xmlElement,arrayElementName,arrayElements)
    if (allocated(column1)) deallocate(column1)
    if (allocated(column2)) deallocate(column2)
    allocate(column1(size(arrayElements)))
    allocate(column2(size(arrayElements)))
    do i=1,size(arrayElements)
       arrayElement => arrayElements(i-1)%element
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
       column2(i)=dataValues(2)
    end do
    return
  end subroutine XML_Array_Read_Two_Column

  subroutine XML_List_Array_Read_One_Column(xmlElements,arrayElementName,column1)
    !!{RST
    Read one column of data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, node
    implicit none
    type            (xmlNodeList), intent(in   ), dimension(0:)               :: xmlElements
    character       (len=*      ), intent(in   )                              :: arrayElementName
    double precision             , intent(inout), allocatable  , dimension(:) :: column1
    type            (node       ), pointer                                    :: arrayElement
    double precision             , dimension(1)                               :: dataValues
    integer                                                                   :: i

    if (allocated(column1)) deallocate(column1)
    allocate(column1(size(xmlElements)))
    do i=1,size(xmlElements)
       arrayElement => XML_Get_First_Element_By_Tag_Name(xmlElements(i-1)%element,arrayElementName)
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_List_Array_Read_One_Column

  subroutine XML_List_Double_Array_Read_Static_One_Column(xmlElements,arrayElementName,column1)
    !!{RST
    Read one column of integer data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, node
    implicit none
    type            (xmlNodeList), intent(in   ), dimension(0:) :: xmlElements
    character       (len=*      ), intent(in   )                :: arrayElementName
    double precision             , intent(inout), dimension(:)  :: column1
    type            (node       ), pointer                      :: arrayElement
    double precision             , dimension(1)                 :: dataValues
    integer                                                     :: i

    do i=1,size(xmlElements)
       arrayElement => XML_Get_First_Element_By_Tag_Name(xmlElements(i-1)%element,arrayElementName)
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_List_Double_Array_Read_Static_One_Column

  subroutine XML_List_Integer_Array_Read_Static_One_Column(xmlElements,arrayElementName,column1)
    !!{RST
    Read one column of integer data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, node
    implicit none
    type     (xmlNodeList), intent(in   ), dimension(0:) :: xmlElements
    character(len=*      ), intent(in   )                :: arrayElementName
    integer               , intent(inout), dimension(:)  :: column1
    type     (node       ), pointer                      :: arrayElement
    integer               , dimension(1)                 :: dataValues
    integer                                              :: i

    do i=1,size(xmlElements)
       arrayElement => XML_Get_First_Element_By_Tag_Name(xmlElements(i-1)%element,arrayElementName)
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_List_Integer_Array_Read_Static_One_Column

  subroutine XML_List_Character_Array_Read_Static_One_Column(xmlElements,arrayElementName,column1)
    !!{RST
    Read one column of character data from an array of XML elements.
    !!}
    use :: FoX_dom, only : extractDataContent, node
    implicit none
    type     (xmlNodeList     ), intent(in   ), dimension(0:) :: xmlElements
    character(len=*           ), intent(in   )                :: arrayElementName
    character(len=*           ), intent(inout), dimension(:)  :: column1
    type     (node            ), pointer                      :: arrayElement
    character(len=len(column1)), dimension(1)                 :: dataValues
    integer                                                   :: i

    do i=1,size(xmlElements)
       arrayElement => XML_Get_First_Element_By_Tag_Name(xmlElements(i-1)%element,arrayElementName)
       call extractDataContent(arrayELement,dataValues)
       column1(i)=dataValues(1)
    end do
    return
  end subroutine XML_List_Character_Array_Read_Static_One_Column
  
  subroutine XML_Get_Child_Elements(xmlElement,elements)
    !!{RST
    Return a list of pointers to all child nodes.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: FoX_DOM      , only : getFirstChild, getNextSibling, hasChildNodes, node
    implicit none
    type   (xmlNodeList), intent(inout), allocatable, dimension(:) :: elements
    type   (node       ), intent(in   ), pointer                   :: xmlElement
    type   (node       ), pointer                                  :: childNode
    integer(c_size_t   )                                           :: countElements
    
    countElements=0_c_size_t
    if (hasChildNodes(xmlElement)) then
       childNode => getFirstChild(xmlElement)
       do while (associated(childNode))
          countElements=countElements+1_c_size_t
          childNode => getNextSibling(childNode)
       end do
    end if
    if (allocated(elements)) deallocate(elements)
    allocate(elements(0:countElements-1))
    if (hasChildNodes(xmlElement)) then
       countElements =  0_c_size_t
       childNode     => getFirstChild(xmlElement)
       do while (associated(childNode))
          elements(countElements)%element => childNode
          countElements=countElements+1_c_size_t
          childNode => getNextSibling(childNode)
       end do
    end if
    return
  end subroutine XML_Get_Child_Elements
  
  subroutine XML_Tag_Name_Parse(tagName,tagName_,attributeName,attributeValue,elementIndex)
    !!{RST
    Parse an XPath-like ``tagName`` that may contain an attribute predicate (``[@attribute='value']``) and/or a positional
    predicate (``[N]``). Returns the bare tag name in ``tagName_``, the attribute name and value (empty strings if no attribute
    predicate is present), and the 1-based positional index in ``elementIndex`` (zero if no positional predicate is present). A
    positional predicate, if present, must be the final component of the tag name.
    !!}
    implicit none
    character(len=*           ), intent(in   ) :: tagName
    character(len=*           ), intent(  out) :: tagName_      , attributeName, &
         &                                        attributeValue
    integer                    , intent(  out) :: elementIndex
    character(len=len(tagName))                :: tagBase
    integer                                    :: openBracket   , closeBracket , &
         &                                        i

    ! Extract any trailing positional predicate `[N]`. Such a predicate is always the final component of the tag name, so we
    ! find the last `[` and treat it as a positional predicate only if its contents consist solely of digits.
    elementIndex=0
    tagBase     =tagName
    openBracket =index(tagName,"[",back=.true.)
    if (openBracket > 0) then
       closeBracket=index(tagName(openBracket:),"]")
       if (closeBracket > 0) then
          closeBracket=closeBracket+openBracket-1
          if (closeBracket > openBracket+1 .and. verify(tagName(openBracket+1:closeBracket-1),"0123456789") == 0) then
             ! Decode the index arithmetically rather than with an internal `read`. This subroutine can be reached with the
             ! `gfortranInternalIO_` lock already held by a caller---in particular from within a `!$omp critical
             ! (FoX_DOM_Access)` section, which the `threadSafeIO` source-tree processor rewrites to that same lock, and which
             ! would also wrap any I/O statement here in that lock. As OpenMP critical sections are not reentrant, an internal
             ! `read` here deadlocks. The substring is guaranteed to contain only digits by the `verify()` test above.
             do i=openBracket+1,closeBracket-1
                elementIndex=10*elementIndex+iachar(tagName(i:i))-iachar("0")
             end do
             tagBase=tagName(1:openBracket-1)
          end if
       end if
    end if
    ! Extract any attribute predicate `[@attribute='value']` from the remaining tag name.
    if (index(tagBase,"[@") > 0) then
       tagName_      =tagBase(                    1:index(tagBase,"[@")-1)
       attributeName =tagBase(index(tagBase,"[@")+2:index(tagBase,"=" )-1)
       attributeValue=tagBase(index(tagBase,"=" )+2:index(tagBase,"]" )-2)
    else
       tagName_      =tagBase
       attributeName =""
       attributeValue=""
    end if
    return
  end subroutine XML_Tag_Name_Parse

  recursive subroutine XML_Get_Elements_By_Tag_Name(xmlElement,tagName,elements,directChildrenOnly)
    !!{RST
    Return a list of pointers to all nodes matching a given ``tagName``. By default the search descends recursively through all
    descendants of ``xmlElement``. If ``directChildrenOnly`` is set then only the direct children of ``xmlElement`` are
    considered---this mode is required to use a positional (``[N]``) predicate in the ``tagName``, since such a predicate selects
    the ``N``-th matching direct child.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: FoX_DOM      , only : Element_Node, getAttribute, getFirstChild, getNextSibling, &
    &                                       getNodeName , getNodeType , hasChildNodes, node
    use            :: Error        , only : Error_Report
    implicit none
    type     (xmlNodeList     ), intent(inout), allocatable , dimension(:) :: elements
    integer  (c_size_t        )                                            :: countElements     , offset
    type     (node            ), intent(in   ), pointer                    :: xmlElement
    character(len=*           ), intent(in   )                             :: tagName
    logical                    , intent(in   ), optional                   :: directChildrenOnly
    type     (node            ), pointer                                   :: childNode
    type     (xmlNodeList     ), allocatable  , dimension(:)               :: childElements
    logical                                                                :: matchAll          , matches
    integer                                                                :: elementIndex      , matchCount
    character(len=len(tagName))                                            :: tagName_          , attributeName, &
         &                                                                    attributeValue
    !![
    <optionalArgument name="directChildrenOnly" defaultsTo=".false."/>
    !!]

    call XML_Tag_Name_Parse(tagName,tagName_,attributeName,attributeValue,elementIndex)
    if (elementIndex > 0 .and. .not.directChildrenOnly_) call Error_Report('positional XPath predicate (e.g. `[15]`) is supported only when `directChildrenOnly` is set'//{introspection:location})
    countElements=XML_Count_Elements_By_Tag_Name(xmlElement,tagName,directChildrenOnly=directChildrenOnly_)
    offset       =0_c_size_t
    matchCount   =0
    if (allocated(elements)) deallocate(elements)
    allocate(elements(0:countElements-1))
    matchAll=trim(tagName_) == "*"
    if (hasChildNodes(xmlElement)) then
       childNode => getFirstChild(xmlElement)
       do while (associated(childNode))
          if (.not.directChildrenOnly_) then
             call XML_Get_Elements_By_Tag_Name(childNode,tagName,childElements)
             elements(offset:offset+size(childElements)-1)=childElements
             offset=offset+size(childElements)
             deallocate(childElements)
          end if
          if (getNodeType(childNode) == Element_Node .and. (matchAll .or. getNodeName(childNode) == trim(tagName_))) then
             matches=attributeName == "" .or. getAttribute(childNode,trim(attributeName)) == trim(attributeValue)
             if (matches) then
                matchCount=matchCount+1
                if (elementIndex == 0 .or. matchCount == elementIndex) then
                   elements(offset)%element => childNode
                   offset=offset+1_c_size_t
                end if
             end if
          end if
          childNode => getNextSibling(childNode)
       end do
    end if
    return
  end subroutine XML_Get_Elements_By_Tag_Name
  
  recursive function XML_Count_Elements_By_Tag_Name(xmlElement,tagName,directChildrenOnly) result(countElements)
    !!{RST
    Return a count of all nodes matching a given ``tagName``. See ``XML_Get_Elements_By_Tag_Name`` for a
    description of the ``directChildrenOnly`` argument.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: FoX_DOM      , only : Element_Node, getAttribute, getFirstChild, getNextSibling, &
    &                                       getNodeName , getNodeType , hasChildNodes, node
    use            :: Error        , only : Error_Report
    implicit none
    integer  (c_size_t        )                          :: countElements
    type     (node            ), intent(in   ), pointer  :: xmlElement
    character(len=*           ), intent(in   )           :: tagName
    logical                    , intent(in   ), optional :: directChildrenOnly
    type     (node            ), pointer                 :: childNode
    logical                                              :: matchAll
    integer                                              :: elementIndex      , matchCount
    character(len=len(tagName))                          :: tagName_          , attributeName, &
         &                                                  attributeValue
    !![
    <optionalArgument name="directChildrenOnly" defaultsTo=".false."/>
    !!]

    call XML_Tag_Name_Parse(tagName,tagName_,attributeName,attributeValue,elementIndex)
    if (elementIndex > 0 .and. .not.directChildrenOnly_) call Error_Report('positional XPath predicate (e.g. `[15]`) is only supported when `directChildrenOnly` is set'//{introspection:location})
    countElements=0_c_size_t
    matchCount   =0
    matchAll     =trim(tagName_) == "*"
    if (hasChildNodes(xmlElement)) then
       childNode => getFirstChild(xmlElement)
       do while (associated(childNode))
          if (.not.directChildrenOnly_) countElements=countElements+XML_Count_Elements_By_Tag_Name(childNode,tagName)
          if (getNodeType(childNode) == Element_Node .and. (matchAll .or. getNodeName(childNode) == trim(tagName_))) then
             if (attributeName == "" .or. getAttribute(childNode,trim(attributeName)) == trim(attributeValue)) then
                matchCount=matchCount+1
                if (elementIndex == 0 .or. matchCount == elementIndex) countElements=countElements+1_c_size_t
             end if
          end if
          childNode => getNextSibling(childNode)
       end do
    end if
    return
  end function XML_Count_Elements_By_Tag_Name

  function XML_Get_First_Element_By_Tag_Name(xmlElement,tagName,directChildrenOnly) result(element)
    !!{RST
    Return a pointer to the first node in an XML node that matches the given ``tagName``.
    !!}
    use :: FoX_dom, only : getParentNode, node
    use :: Error  , only : Error_Report
    implicit none
    type     (node            ), pointer                     :: element
    type     (node            ), intent(in   ), pointer      :: xmlElement
    character(len=*           ), intent(in   )               :: tagName
    logical                    , intent(in   ), optional     :: directChildrenOnly
    type     (xmlNodeList     ), allocatable  , dimension(:) :: elementList
    type     (node            ), pointer                     :: parent
    character(len=len(tagName))                              :: currentTagName    , path
    integer                                                  :: pathPosition      , i
    logical                                                  :: found
    !![
    <optionalArgument name="directChildrenOnly" defaultsTo=".false."/>
    !!]

    ! Validate.
    if (index(tagName,"//") > 0                               ) call Error_Report('XPath `//` operator is not supported'                       //{introspection:location})
    if (index(tagName,"/" ) > 0 .and. .not.directChildrenOnly_) call Error_Report('only direct children supported when using XPath expressions'//{introspection:location})
    ! Find element.
    element => xmlElement
    path=tagName
    do while (path /= "")
       pathPosition=index(path,"/")
       if (pathPosition == 0) then
          currentTagName=path
          path          =""
       else
          currentTagName=path(             1:pathPosition-1)
          path          =path(pathPosition+1:len(path)     )
       endif
       call XML_Get_Elements_By_Tag_Name(element,currentTagName,elementList,directChildrenOnly=directChildrenOnly_)
       if (size(elementList) < 1) then
          call Error_Report('no elements match tag name "'//trim(currentTagName)//'"'//{introspection:location})
       else
          if (directChildrenOnly_) then
             found=.false.
             do i=0,size(elementList)-1
                parent => getParentNode(elementList(i)%element)
                if (associated(parent,element)) then
                   found=.true.
                   element => elementList(i)%element
                   exit
                end if
             end do
             if (.not.found) call Error_Report('no direct child elements match tag name "'//trim(currentTagName)//'"'//{introspection:location})
          else
             element => elementList(0)%element
          end if
       end if
    end do
    return
  end function XML_Get_First_Element_By_Tag_Name

  logical function XML_Path_Exists(xmlElement,path,pathFailed)
    !!{RST
    Return true if the supplied ``path`` exists in the supplied ``xmlElement``. If the path does not exist and the optional
    ``pathFailed`` argument is present, it is set to the portion of ``path`` up to and including the first segment that could not
    be matched. This is useful for constructing informative error messages that indicate where in the path resolution failed.
    !!}
    use :: FoX_dom           , only : ELEMENT_NODE , getElementsByTagName, getLength, getNodeType, &
    &                                 getParentNode, node
    use :: ISO_Varying_String, only : assignment(=), operator(//)
    implicit none
    type     (node          ), intent(in   ), pointer      :: xmlElement
    character(len=*         ), intent(in   )               :: path
    type     (varying_string), intent(  out), optional     :: pathFailed
    type     (node          ), pointer                     :: element     , child         , &
         &                                                    parent
    character(len=len(path) )                              :: currentPath , currentTagName
    type     (varying_string)                              :: pathSoFar
    logical                                                :: firstSegment
    integer                                                :: pathPosition, i
    type     (xmlNodeList   ), allocatable  , dimension(:) :: elementList

    XML_Path_Exists =  .true.
    element         => xmlElement
    currentPath     =  path
    firstSegment    =  .true.
    do while (currentPath /= "")
       pathPosition=index(currentPath,"/")
       if (pathPosition == 0) then
          currentTagName=currentPath
          currentPath   =""
       else
          currentTagName=currentPath(             1:pathPosition-1)
          currentPath   =currentPath(pathPosition+1:len(path)     )
       endif
       if (firstSegment) then
          pathSoFar   =                 trim(currentTagName)
          firstSegment=.false.
       else
          pathSoFar   =pathSoFar//"/"//trim(currentTagName)
       end if
       call XML_Get_Elements_By_Tag_Name(element,currentTagName,elementList,directChildrenOnly=.true.)
       if (size(elementList) < 1) then
          XML_Path_Exists=.false.
          if (present(pathFailed)) pathFailed=pathSoFar
          return
       else
          XML_Path_Exists=.false.
          do i=0,size(elementList)-1
             child  => elementList  (i    )%element
             parent => getParentNode(child)
             if (getNodeType(child) == ELEMENT_NODE .and. associated(parent,element)) then
                element => child
                XML_Path_Exists=.true.
                exit
             end if
          end do
          if (.not.XML_Path_Exists) then
             if (present(pathFailed)) pathFailed=pathSoFar
             return
          end if
       end if
    end do
    return
  end function XML_Path_Exists

  function XML_Parse_VarStr(fileName,iostat,ex,fileNameCurrent) result(document)
    !!{RST
    Parse an XML document, automatically resolve XInclude references.
    !!}
    use :: FoX_dom           , only : DOMException, node
    use :: ISO_Varying_String, only : char
    implicit none
    type   (node          ), pointer                 :: document
    type   (varying_string), intent(in   )           :: fileName
    type   (varying_string), intent(  out), optional :: fileNameCurrent
    integer                , intent(inout), optional :: iostat
    type   (DOMException  ), intent(  out), optional :: ex

    document => XML_Parse(char(fileName),iostat,ex,fileNameCurrent)
    return
  end function XML_Parse_VarStr
  
  function XML_Parse_Char(fileName,iostat,ex,fileNameCurrent) result(document)
    !!{RST
    Parse an XML document, automatically resolve XInclude references.
    !!}
    use :: File_Utilities    , only : File_Exists  , File_Name         , File_Name_Expand, File_Path
    use :: FoX_dom           , only : DOMException , ELEMENT_NODE      , destroy         , getAttribute  , &
    &                                 getChildNodes, getDocumentElement, getFirstChild   , getNextSibling, &
    &                                 getNodeName  , getNodeType       , getParentNode   , hasAttribute  , &
    &                                 hasChildNodes, importNode        , inException     , insertBefore  , &
    &                                 node         , parseFile         , removeChild     , replaceChild  , &
    &                                 setAttribute , setLiveNodeLists
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : assignment(=), char              , extract         , len           , &
    &                                 operator(//) , operator(/=)      , operator(==)
    implicit none
    type     (node            ), pointer                     :: document           , nodeNew       , &
         &                                                      nodeCurrent        , nodeParent    , &
         &                                                      nodeXInclude       , nodeImported  , &
         &                                                      nodeInsert         , nodeNext
    character(len=*           ), intent(in   )               :: fileName
    type     (varying_string  ), intent(  out), optional     :: fileNameCurrent
    integer                    , intent(inout), optional     :: iostat
    type     (DOMException    ), intent(  out), optional     :: ex
    type     (xmlNodeList     ), allocatable  , dimension(:) :: nodesCurrent
    type     (xincludeNode    ), allocatable  , dimension(:) :: stack              , stackTmp
    type     (xincludeNodeList), allocatable  , dimension(:) :: stackList          , stackListTmp
    integer                    , parameter                   :: stackExpandCount=10
    integer                                                  :: stackCount         , stackListCount, &
         &                                                      i                  , countElements
    type     (varying_string  )                              :: filePath           , fileLeaf      , &
         &                                                      nameInsert         , fileNameFull  , &
         &                                                      fileName_
    character(len=1           )                              :: xpointerClose      , fileNameStart
    character(len=9           )                              :: xpointerOpen
    logical                                                  :: allElements

    ! Expand the file name. Trim it first, as a fixed-length name would otherwise carry its trailing blanks into the path of every
    ! file parsed, including that returned in `fileNameCurrent`.
    fileName_=File_Name_Expand(trim(fileName))
    ! Extract the path and leaf name to our document.
    filePath=File_Path(fileName_)
    fileLeaf=File_Name(fileName_)
    ! Initialize the XInclude reference stack.
    allocate(stack(stackExpandCount))
    stackCount                     =  1
    document                       => null()
    stack(stackCount)%nodeParent   => null()
    stack(stackCount)%nodeXInclude => null()
    stack(stackCount)%fileName     =  fileLeaf
    stack(stackCount)%xPath        =  ""
    ! Initialize the nodeList stack.
    allocate(stackList(stackExpandCount))
    ! Process the document.
    allElements=.false.
    do while (stackCount > 0)
       ! Construct the full filename.
       fileNameStart=extract(stack(stackCount)%fileName,1,1)
       if (fileNameStart == "/") then
          fileNameFull=          stack(stackCount)%fileName
       else
          fileNameFull=filePath//stack(stackCount)%fileName
       end if
       if (present(fileNameCurrent)) fileNameCurrent=fileNameFull
       ! Check that file exists.
       if (.not.File_Exists(fileNameFull)) call Error_Report('file "'//char(fileNameFull)//'" does not exist'//{introspection:location})
       ! Parse the document.
       nodeNew => parseFile(char(fileNameFull),iostat=iostat,ex=ex)
       if (present(iostat).and.iostat /= 0.or.present(ex).and.inException(ex)) return
       ! Paths in any xi:include elements are relative to the file they are defined in. We must update this to be relative to our base parameter file.
       call XML_Get_Elements_By_Tag_Name(nodeNew,"xi:include",nodesCurrent)
       do i=0,size(nodesCurrent)-1
          nodeCurrent => nodesCurrent(i)%element
          if (getNodeName(nodeCurrent) == "xi:include") then
             if (.not.hasAttribute(nodeCurrent,"href")) call Error_Report("missing 'href' in XInclude"//{introspection:location})
             fileNameFull =getAttribute(nodeCurrent,"href")
             fileNameStart=extract(fileNameFull,1,1)
             if (fileNameStart /= "/") then
                fileNameFull=File_Path(stack(stackCount)%fileName)//getAttribute(nodeCurrent,"href")
                call setAttribute(nodeCurrent,"href",char(fileNameFull))
             end if
          end if
       end do
       ! Process the file into our combined document.
       nodeParent   => stack(stackCount)%nodeParent
       nodeXInclude => stack(stackCount)%nodeXInclude
       if (stack(stackCount)%xPath == "") then
          nodeInsert => getDocumentElement(nodeNew)
          nameInsert =  ""
       else
          if (XML_Path_Exists(nodeNew,char(stack(stackCount)%xPath))) then
             nodeInsert  => XML_Get_First_Element_By_Tag_Name(nodeNew,char(stack(stackCount)%xPath),directChildrenOnly=.true.)
             nameInsert  =  getNodeName  (nodeInsert)
             nodeInsert  => getParentNode(nodeInsert)
             allElements =  extract(stack(stackCount)%xPath,len(stack(stackCount)%xPath),len(stack(stackCount)%xPath)) == "*"
          else
             call Error_Report("XPath '"//stack(stackCount)%xPath//"' not found"//{introspection:location})
          end if
       end if
       ! We drop the entire stack after popping off just one element. This is because when we insert a new node into the document
       ! it will change all of the pointers, so we must rescan it to handle any additional xi:include elements.
       stackCount=0
       ! Insert this document.
       if (associated(nodeParent)) then
          ! Insert the newly parsed document into the parent node.
          if (nameInsert == "") then
             nodeImported => importNode  (document  ,nodeInsert  ,.true.      )
             call destroy(nodeNew)
             nodeNew      => replaceChild(nodeParent,nodeImported,nodeXInclude)
          else
             countElements =  0
             nodeCurrent   => getFirstChild(nodeInsert)
             do while (associated(nodeCurrent))
                if ((allElements .and. getNodeType(nodeCurrent) == ELEMENT_NODE) .or. getNodeName(nodeCurrent) == nameInsert) countElements=countElements+1
                nodeCurrent => getNextSibling(nodeCurrent)
             end do
             i           =  0
             nodeCurrent => getFirstChild(nodeInsert)
             do while (associated(nodeCurrent))
                nodeNext => getNextSibling(nodeCurrent)
                if ((getNodeType(nodeCurrent) /= ELEMENT_NODE .and. i > 0 .and. i < countElements) .or. (allElements .and. getNodeType(nodeCurrent) == ELEMENT_NODE) .or. getNodeName(nodeCurrent) == nameInsert) then
                   if (getNodeName(nodeCurrent) == nameInsert) i=i+1
                   nodeImported => importNode  (document,nodeCurrent,.true.)
                   nodeCurrent  => insertBefore(getParentNode(nodeXInclude),nodeImported,nodeXInclude)
                end if
                nodeCurrent => nodeNext
             end do
             call destroy(nodeNew)
             nodeNew      => getParentNode(        nodeXInclude) ! Reprocess from the parent to ensure we capture all newly added nodes.
             nodeXInclude => removeChild  (nodeNew,nodeXInclude)
          end if
       else
          ! No node, this is therefore the base document.
          document => nodeNew
          call setLiveNodeLists(document,.false.)
       end if
       ! Search for any XIncludes - rescan the entire document as we can handle inserting only one xi:include element at a time.
       stackListCount=0
       if (hasChildNodes(document)) then
          stackListCount=1
          call XML_Get_Child_Elements(document,stackList(stackListCount)%nodes)
       end if
       do while (stackListCount > 0)
          nodesCurrent  =stackList(stackListCount)%nodes
          stackListCount=          stackListCount       -1
          do i=0,size(nodesCurrent)-1
             nodeCurrent => nodesCurrent(i)%element
             if (getNodeName(nodeCurrent) == "xi:include") then
                if (.not.hasAttribute(nodeCurrent,"href")) call Error_Report("missing 'href' in XInclude"//{introspection:location})
                if (stackCount == size(stack)) then
                   call Move_Alloc(stack,stackTmp)
                   allocate(stack(stackCount+stackExpandCount))
                   stack(1:stackCount)=stackTmp
                   deallocate(stackTmp)
                end if
                stackCount                     =  stackCount+1
                stack(stackCount)%fileName     =  getAttribute (nodeCurrent,"href")
                stack(stackCount)%nodeParent   => getParentNode(nodeCurrent       )
                stack(stackCount)%nodeXInclude =>               nodeCurrent
                if (hasAttribute(nodeCurrent,"xpointer")) then
                   stack(stackCount)%xPath=getAttribute(nodeCurrent,"xpointer")
                   xpointerOpen =extract(stack(stackCount)%xPath,                          1 ,                          9 )
                   xpointerClose=extract(stack(stackCount)%xPath,len(stack(stackCount)%xPath),len(stack(stackCount)%xPath))
                   if     (                              &
                        &   xpointerOpen  == "xpointer(" &
                        &  .and.                         &
                        &   xpointerClose == ")"         &
                        & ) then
                      stack(stackCount)%xPath=extract(stack(stackCount)%xPath,10,len(stack(stackCount)%xPath)-1)
                   else
                      call Error_Report("malformed XPath in XPointer: '"//stack(stackCount)%xPath//"'"//{introspection:location})
                   end if
                else
                   stack(stackCount)%xPath=""
                end if
             end if
             ! Add any child nodes to the nodeList stack.
             if (hasChildNodes(nodeCurrent)) then
                if (stackListCount == size(stackList)) then
                   call Move_Alloc(stackList,stackListTmp)
                   allocate(stackList(stackListCount+stackExpandCount))
                   stackList(1:stackListCount)=stackListTmp
                   deallocate(stackListTmp)
                end if
                stackListCount=stackListCount+1
                call XML_Get_Child_Elements(nodeCurrent,stackList(stackListCount)%nodes)
             end if
          end do
       end do
    end do
    call setLiveNodeLists(document,.true.)
    return
  end function XML_Parse_Char

  function XML_Parse_Error_Hint(fileName) result(message)
    !!{RST
    Return a hint explaining why the XML file ``fileName`` could not be parsed by FoX, for inclusion in an error message.

    FoX rejects any non-ASCII character (anywhere in the file, including in comments) unless the file declares its encoding,
    e.g. ``<?xml version="1.0" encoding="UTF-8"?>``, and rejects a byte order mark in all cases. FoX reports such failures with
    only a generic parse error code. Tools such as ``xmllint`` follow the XML standard, which assumes UTF-8 when no encoding is
    declared, and so accept such files without complaint. This function therefore checks for these cases, and if it finds one
    returns a hint locating the offending characters. Otherwise it returns a generic hint suggesting ``xmllint`` to locate the
    error.
    !!}
    use :: Display           , only : displayGreen , displayReset
    use :: ISO_Varying_String, only : assignment(=), operator(//)
    use :: String_Handling   , only : operator(//)
    implicit none
    type     (varying_string  )                :: message
    character(len=*           ), intent(in   ) :: fileName
    integer                    , parameter     :: countRunsReportMaximum=10
    character(len=3           ), parameter     :: byteOrderMark         =char(239)//char(187)//char(191)
    character(len=:           ), allocatable   :: content
    type     (varying_string  )                :: locations
    integer                                    :: fileUnit                                              , status        , &
         &                                        fileSize                                              , i             , &
         &                                        j                                                     , line          , &
         &                                        column                                                , countNonASCII , &
         &                                        lengthSequence                                        , codePoint     , &
         &                                        byte                                                  , declarationEnd, &
         &                                        countRuns                                             , runLine       , &
         &                                        runStart                                              , runEnd        , &
         &                                        runCode
    logical                                    :: hasEncoding
    character(len=8           )                :: label

    message=displayGreen()//"HELP:"//displayReset()//" "
    ! Read the entire file.
    status=-1
    inquire(file=fileName,size=fileSize)
    if (fileSize > 0) then
       allocate(character(len=fileSize) :: content)
       open(newUnit=fileUnit,file=fileName,access='stream',form='unformatted',action='read',status='old',iostat=status)
       if (status == 0) then
          read (fileUnit,iostat=status) content
          close(fileUnit)
       end if
    end if
    if (status == 0) then
       if (len(content) >= 3) then
          if (content(1:3) == byteOrderMark) then
             message=message                                                                                               // &
                  &  "this file begins with a byte order mark (the bytes 0xEF 0xBB 0xBF), which the XML parser used by"    // &
                  &  " Galacticus (FoX) does not accept, although other tools, such as `xmllint`, do. Remove it, e.g. with"// &
                  &  " `sed -i '1s/^\xEF\xBB\xBF//' "//trim(fileName)//"`"
             return
          end if
       end if
       ! Look for an encoding declaration in the XML declaration.
       hasEncoding=.false.
       if (index(content,'<?xml') == 1) then
          declarationEnd=index(content,'?>')
          if (declarationEnd > 0) hasEncoding=index(content(1:declarationEnd),'encoding') > 0
       end if
       if (.not.hasEncoding) then
          ! No encoding is declared - locate any non-ASCII characters. Consecutive identical characters on a line are reported
          ! as a single run.
          countNonASCII=0
          countRuns    =0
          runLine      =0
          runStart     =0
          runEnd       =0
          runCode      =0
          locations    =''
          line         =1
          column       =0
          i            =0
          do while (i < len(content))
             i=i+1
             if (content(i:i) == char(10)) then
                line  =line+1
                column=0
                cycle
             end if
             column=column+1
             byte  =ichar(content(i:i))
             if (byte < 128) cycle
             countNonASCII=countNonASCII+1
             ! Decode the UTF-8 sequence to find the code point.
             if      (byte >= 240) then
                lengthSequence=4
                codePoint     =byte-240
             else if (byte >= 224) then
                lengthSequence=3
                codePoint     =byte-224
             else if (byte >= 192) then
                lengthSequence=2
                codePoint     =byte-192
             else
                lengthSequence=1
                codePoint     =    -  1
             end if
             do j=1,lengthSequence-1
                if (i+j > len(content)) then
                   codePoint=-1
                   exit
                end if
                byte=ichar(content(i+j:i+j))
                if (byte < 128 .or. byte >= 192) then
                   codePoint=-1
                   exit
                end if
                codePoint=codePoint*64+(byte-128)
             end do
             if (codePoint < 0) then
                ! Not valid UTF-8 - record the (negated) byte value instead.
                codePoint=-ichar(content(i:i))
             else
                ! Skip the remaining bytes of this character, so that columns count characters, not bytes.
                i=i+lengthSequence-1
             end if
             if (line == runLine .and. column == runEnd+1 .and. codePoint == runCode) then
                runEnd=column
             else
                call runReport()
                runLine =line
                runStart=column
                runEnd  =column
                runCode =codePoint
             end if
          end do
          call runReport()
          if (countNonASCII > 0) then
             if (countRuns > countRunsReportMaximum) locations=locations//char(10)//"   ... and "//(countRuns-countRunsReportMaximum)//" more"
             message=message                                                                                                                   // &
                  &  "this file contains non-ASCII characters but does not declare its encoding. The XML parser used by Galacticus"            // &
                  &  " (FoX) accepts non-ASCII characters only if the encoding is declared, although other tools, such as `xmllint`,"          // &
                  &  " assume UTF-8 and so will not report this problem. Non-ASCII characters were found at:"                                  // &
                  &  locations                                                                                                       //char(10)// &
                  &  "Either remove these characters (they are often introduced by copying text from a document or web page), or"              // &
                  &  " begin the file with an XML declaration giving its encoding: `<?xml version=""1.0"" encoding=""UTF-8""?>`"
             return
          end if
       end if
    end if
    message=message//"check that the XML in this file is valid (e.g. `xmllint --noout "//trim(fileName)//"` will display most XML errors)"
    return

  contains

    subroutine runReport()
      !!{RST
      Add the current run of identical non-ASCII characters (if any) to the list of locations.
      !!}
      implicit none

      if (runLine == 0) return
      countRuns=countRuns+1
      if (countRuns > countRunsReportMaximum) return
      locations=locations//char(10)//"   line "//runLine
      if (runEnd > runStart) then
         locations=locations//", columns "//runStart//"-"//runEnd//": "
      else
         locations=locations//", column " //runStart             //": "
      end if
      if (runCode < 0) then
         write (label,'(z2.2)') -runCode
         locations=locations//"byte 0x"//trim(label)//" (not valid UTF-8)"
      else
         write (label,'(z4.4)') runCode
         locations=locations//"U+"//trim(label)
         select case (runCode)
         case (int(z'00A0'))
            locations=locations//" (no-break space)"
         case (int(z'200B'))
            locations=locations//" (zero-width space)"
         case (int(z'2013'),int(z'2014'))
            locations=locations//" (dash)"
         case (int(z'2018'),int(z'2019'),int(z'201C'),int(z'201D'))
            locations=locations//" (curly quote)"
         end select
      end if
      return
    end subroutine runReport
  end function XML_Parse_Error_Hint

end module IO_XML
