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
Contains a module which displays a banner for Galacticus.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

module Display_Banner
  !!{RST
  Displays a banner for Galacticus.
  !!}
  implicit none
  private
  public :: Display_Banner_Show

  ! The banner image. Each character is one pixel, and gives the position in ``paletteGlyphs`` of the (hexadecimal RGB) color of
  ! that pixel in ``palette``. Generated from ``docs/New_Logo_Galaxy_192_Transparent.png`` by ``scripts/aux/bannerLogo.py`` - do
  ! not edit by hand.
  ! BEGIN BANNER IMAGE
  integer          , parameter                         :: imageWidth   =80, imageHeight=58, paletteSize=73
  character(len=73), parameter                         :: paletteGlyphs='.0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-*/=_,;?@'
  character(len=6 ), parameter, dimension(paletteSize) :: palette      =[                                                         &
       &  '000000', '050504', '0c0b09', '13120e', '1b1a14', '22211b', '2b2920', '343124', '3d3a2b', '3b3b3a', '4b4730', '464439', &
       &  '484849', '524e3e', '57564f', '655b41', '4d5867', '696550', '776d3b', '62615d', '69696b', '7a7252', '5f6c7f', '757267', &
       &  '867b51', '747474', '6a788e', '938856', '8d7f66', '858275', '818184', '998d6c', 'a49760', '8a8b90', '939186', 'b7a55a', &
       &  '959699', 'a8a07f', 'b8ab6a', 'a09f9a', '8a9cb7', 'aaa58f', '9c9da5', 'a7a7a9', 'bab28b', 'ceba71', 'b2af9d', 'c7b982', &
       &  'bfb99b', 'b3b3b0', 'e7d168', 'cec290', 'd9c780', '9fb5d4', 'c8c4a7', 'e9d27b', 'd6ce99', 'fde169', 'e8d98a', 'f6de77', &
       &  'e6dc9d', 'cbcbcb', 'ded8ad', 'fded80', 'f1e894', 'd8d5c4', 'ece8a8', 'd0d2dc', 'fef492', 'fef8a1', 'fffbaf', 'fffdbf', &
       &  'fffed1' &
       & ]
  character(len=imageWidth), parameter, dimension(imageHeight) :: image=[ &
       &  '..................................0000000000000000000000000000.................A', &
       &  '.....4..6....6...................000001111000011111311100000000.................', &
       &  '...........................O...000000151111111111111541311000000................', &
       &  '...........d.................000000011af311111112221111145O0000500..............', &
       &  '..........................000000000111Jf521112222222222511110000000.....q.......', &
       &  '....................0.0.0000000000111124222222333433332222111100000F0....4......', &
       &  '..8.......8.....0000000000000000011112222222234RUZJ544333221I110000000..........', &
       &  '4...............000000000E00001111112222J233445UaWg8CKG8332211111000500.........', &
       &  '...............00211111000001111112222233334456ZZZW6AoeZO332221111000000........', &
       &  '..............0001834111100111112222333444555KemcmI7IgWZT4332221111C00000.......', &
       &  '..............0001ICeW31111111222233445569G77CfgTge9MTZf75443322221110000.......', &
       &  '.............000017cZf51111112223345566EQkujZSrmKMYbpbcg765544332221140000......', &
       &  '.............000018fZ82111122233y5669YYnuupjvomltopvuujc9UIE55446V62110000......', &
       &  '............00030128322112223345669bnuuuspjlwrllvtrwuuoohoghUN554If5R110000.....', &
       &  '............0000211111112223L4569iww+++vllttvvwvtlouwuuuwswppjfC58I35110000.....', &
       &  '...........00000001111122234567Ns+++++lcttjgeXZcgevwvsuuuwwwpesW654321100040....', &
       &  '..........00000000011112233567b++++++omcgccccfgggfcjrwwpuuuusessUA432214O000....', &
       &  '.......5..006B10004111122346Hi++++_-rjgmgcgMIDAAIMSjrpkkvpswwpouiZ8432110000....', &
       &  '..........008f40000111223457s+++_-_-rrccGCSC9777777OgZchchosswwpXcJ432110000....', &
       &  '..........002B0000011123356V++_-_/zz/rrmSSgC97777777ATZgmvsjluwkssc63211O040....', &
       &  '..........00000000011223469++_xx_,,//rmmjmcC99777666677JfgZccwuuwiWT32110000....', &
       &  '...........000000011122356b+__-,/,z/,,,,,-pSGE99776666667JgmmjpspIOT32110000....', &
       &  '............00000011123457U-_//,,,;;;;,,,,,/--VG9776655567OjgmZsSJW832110000....', &
       &  '...........B00000011223469t__r,,,;;;;;;;,,,__x_-+XS76555556AWWZmgXO432110000....', &
       &  '.............000001122356cv_/z,;;;????;;;,,/z__-+ccD655445566YUikWO432110000....', &
       &  '............0000011122367mt_r/,;;???????;;,,//_-+hcD765444455GshXWW422110000....', &
       &  '...........0030001112345Ir__,/;;???@@@???;;,,-x-++hmS65444445DfXTfB321110000...5', &
       &  '...........000000111234GAe__,,;;??@@@@@??;;,,,_o-+vZc654446955AXZW4321105000....', &
       &  '..........000000111223ICge__x/;??@@@@@@??;;,,,__v+vXX6544R5MJ55DfT432110000.....', &
       &  '..E.......00000111122346TGv_xz;??@@@@@@??;;,,,-_-++kX7544338J9iZfI321110000.....', &
       &  '.........00001111222234567h-,r/;??@@@@@??;;,,,__-++acA54433348XZT4321100000.....', &
       &  '.........00051122223334567Sxtzr/??@@@@???;;,,___t++agO64333534UZJ3221E00000.....', &
       &  '........00006BB29i433G6556C-,/z/;???????;;,,,___t+vaZgB4333334BfJ321100000......', &
       &  '........00001Jf55SZT3IWO567-_/z;;;?????;;;,,,___o-eSfW54333334563221400P00......', &
       &  '.........00013J22IZW34JD556ecjrr/;;;;;;;;,,,___-o+eXT6543333NBKM8211000000......', &
       &  '........0000112223333334456Iggggzr,;;;;,,,,____vhvlZI64433335fgfT21100000.......', &
       &  '..P.....000011222333333F4456ACIMXgtz,,,,,,_____ljvSWD743339A6648621100000.......', &
       &  '........00001422333335834T556677Ccgcjllx,___-tphhcTW8543336TW432211000000.......', &
       &  '........0000112aN8533333458556677ACMXcgrmt_t-tattXcI543334Aif53211100000........', &
       &  '........0000112iiZT444E44565556677KAADmcml--ree+pWf6C43338VkWB3211000000........', &
       &  '........0000112DTWW5555A455596666CDgDACDmmlvrvw+aTT543333ApiTT321100000.........', &
       &  '4.......00001123TXaEHG6555KIaTA6A6JT77AAJjgvljlkSWD5433335kXSf321000000.........', &
       &  '........000011234KpuuoX9C6DfZgO7A7WB778AMgmjcWTTTZ54332334Ofaf321000000.........', &
       &  '........000001123KwuuluniZDfgZeaB787DDDMhmggmjcfT84332223ERWWZ32100005..........', &
       &  '........0000011234sukXuuulalhGnkfJIZZgmItmgmgggT6433222P3RWTT421100000..........', &
       &  '.........000001223aaMShsuekvpwwrgfelkmgjtgZW88JB433222222JTW821100000...........', &
       &  '.........000001123BWZTTlkWZgophlhjggwwcfgWZB54433222111126JB21100D000...........', &
       &  '.........0000001123U445DZZggkTgZZmggswOZWTB4433222111111111111000000...7........', &
       &  '..........C00001112233345B6DWZgftggglTOW554332221111111111111000000.............', &
       &  '...........000001111222333445BBJefZATZfB44322211111100000000000000..............', &
       &  '...........000000111112222333444BWB55OWI8322111111000000000000000...............', &
       &  '.....................0000000000000000000000000..................................', &
       &  '.........uuu....uuw...w0000000vvv0000xxxx00zzzzz..z...****..*...=...====........', &
       &  '........u......u...w..w...000v000v00x00000...z....z..*......*...=..=............', &
       &  '........u..uu..uuuww..w......vvvvv00x00......z....z..*......*...=...===.........', &
       &  '........u...u..u...w..w......v...v..x........z....z..*......*...=......=........', &
       &  '.........uuu...u...w..wwwww..v...v...xxxx....z....z...****...**=...====.........', &
       &  '................................................................................' &
       & ]
  ! END BANNER IMAGE

contains

  subroutine Display_Banner_Show
    !!{RST
    Displays the Galacticus banner.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : output_unit
    use            :: Display        , only : displayVerbosity, verbosityLevelSilent
#ifdef USEMPI
    use            :: MPI_Utilities  , only : mpiSelf
#endif
    implicit none
    logical :: showImage

#ifdef USEMPI
    if (mpiSelf%rank() == 0) then
#endif
       if (displayVerbosity() > verbosityLevelSilent) then
          ! Display the image only if not compiled using MPI. MPI intercepts `stdout` making it impossible for us to know if we are
          ! outputting to a `TTY` or not
#ifdef USEMPI
          showImage=.false.
#else
          showImage=terminalShowsImages()
#endif
          if (showImage) then
             call imageShow(supernova=supernovaOccurs())
          else
             write (output_unit,*) '             ##                                     '
             write (output_unit,*) '  ####        #                  #                  '
             write (output_unit,*) ' #   #        #             #                       '
             write (output_unit,*) '#       ###   #  ###   ### ###  ##   ### ## ##   ## '
             write (output_unit,*) '#       #  #  #  #  # #  #  #    #  #  #  #  #  #   '
             write (output_unit,*) '#   ###  ###  #   ### #     #    #  #     #  #   #  '
             write (output_unit,*) ' #   #  #  #  #  #  # #     #    #  #     #  #    # '
             write (output_unit,*) '  ####  #### ### ####  ###   ## ###  ###   #### ##  '
          end if
          write (output_unit,*)
          write (output_unit,*) '© 2009–2026 Andrew Benson'
          write (output_unit,*)
       end if
#ifdef USEMPI
    end if
#endif
    return
  end subroutine Display_Banner_Show

  logical function terminalShowsImages()
    !!{RST
    Return ``true`` if ``stdout`` is a terminal which is able to show the banner image, and the user has not asked for output
    without color (by setting the ``NO_COLOR`` environment variable).
    !!}
    use :: System_Output, only : stdOutColumns, stdOutIsATTY
    implicit none
    character(len=32) :: terminal
    integer           :: lengthNoColor, status

    terminalShowsImages=.false.
    if (.not.stdOutIsATTY()) return
    call Get_Environment_Variable('NO_COLOR',length=lengthNoColor,status=status)
    if (status == 0 .and. lengthNoColor > 0) return
    ! Exclude terminals which support only a few colors.
    call Get_Environment_Variable('TERM',value=terminal,status=status)
    if (status /= 0) return
    select case (trim(terminal))
    case ('','dumb','linux','vt100','vt102','vt220')
       return
    end select
    ! A width of zero means that the width is unknown - assume that the terminal is sufficiently wide in such cases.
    terminalShowsImages=stdOutColumns() == 0 .or. stdOutColumns() >= imageWidth
    return
  end function terminalShowsImages

  logical function terminalIsTrueColor()
    !!{RST
    Return ``true`` if the terminal advertises support for 24-bit color. (Otherwise, 256 colors are assumed. Note that
    ``COLORTERM`` is typically not passed through ``ssh``.)
    !!}
    implicit none
    character(len=32) :: colorTerminal
    integer           :: status

    call Get_Environment_Variable('COLORTERM',value=colorTerminal,status=status)
    terminalIsTrueColor=status == 0 .and. (colorTerminal == 'truecolor' .or. colorTerminal == '24bit')
    return
  end function terminalIsTrueColor

  integer function randomInteger(countValues)
    !!{RST
    Return a random integer between 1 and ``countValues``. This is seeded from the system clock, and is independent of all other
    random number generators, such that it can not affect the results of a model.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : int64
    implicit none
    integer       , intent(in   ) :: countValues
    integer(int64), parameter     :: modulus    =2147483647_int64, multiplier=48271_int64
    integer(int64), save          :: state      =0_int64
    integer(int64)                :: countClock
    integer                       :: i

    if (state == 0_int64) then
       call System_Clock(countClock)
       state=1_int64+modulo(countClock,modulus-1_int64)
    end if
    ! Use a "minimal standard" generator, taking several steps to decorrelate the result from the seed.
    do i=1,8
       state=modulo(state*multiplier,modulus)
    end do
    randomInteger=1+int(modulo(state,int(countValues,int64)))
    return
  end function randomInteger

  logical function supernovaOccurs()
    !!{RST
    Decide, at random, if a supernova occurs in the banner image. The rate is that of the Milky Way - around two per century - if
    each run is taken to be one year.
    !!}
    implicit none
    integer, parameter :: yearsPerSupernova=50

    supernovaOccurs=randomInteger(yearsPerSupernova) == 1
    return
  end function supernovaOccurs

  subroutine imageShow(supernova)
    !!{RST
    Display the banner image, optionally with a supernova at a random position in the galaxy. Each character cell shows two pixels,
    one above the other, by using the foreground and background colors of an "upper half block" character.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : output_unit
    implicit none
    logical               , intent(in   )                        :: supernova
    character(len=1      ), parameter                            :: escape   =achar(27)
    integer               , dimension(3,imageWidth,imageHeight)  :: pixels
    integer               , dimension(3,paletteSize           )  :: colors
    character(len=:      ), allocatable                          :: line                , codeForeground, &
         &                                                          codeBackground      , codePrevious
    character(len=6      )                                       :: hexadecimal
    logical                                                      :: isTrueColor
    integer                                                      :: i                   , j

    do i=1,paletteSize
       hexadecimal=palette(i)
       read (hexadecimal,'(3z2)') colors(:,i)
    end do
    do j=1,imageHeight
       do i=1,imageWidth
          pixels(:,i,j)=colors(:,index(paletteGlyphs,image(j)(i:i)))
       end do
    end do
    if (supernova) call supernovaAdd(pixels)
    isTrueColor=terminalIsTrueColor()
    do j=1,imageHeight,2
       line        =''
       codePrevious=''
       do i=1,imageWidth
          codeForeground=colorCode(pixels(:,i,j  ),isTrueColor)
          codeBackground=colorCode(pixels(:,i,j+1),isTrueColor)
          if (codeForeground//'/'//codeBackground /= codePrevious) line=line//escape//'[38;'//codeForeground//';48;'//codeBackground//'m'
          codePrevious=codeForeground//'/'//codeBackground
          line        =line//'▀'
       end do
       write (output_unit,'(a)') line//escape//'[0m'
    end do
    return
  end subroutine imageShow

  subroutine supernovaAdd(pixels)
    !!{RST
    Add a supernova to the banner image.
    !!}
    implicit none
    integer, intent(inout), dimension(3,imageWidth,imageHeight) :: pixels
    ! Rows of the image containing the galaxy (below this is the name), and the range of brightness of pixels in which a supernova
    ! may occur. This excludes the sky, and the center of the bulge (against which a supernova would not be visible).
    integer, parameter                                          :: rowMaximum    =50, brightnessMinimum= 80, &
         &                                                         brightnessHost=60, brightnessMaximum=205
    ! The color of the supernova, and the opacity of its glare as a function of offset from its center.
    integer, parameter    , dimension(3      )                  :: color         =[225,240,255]
    real   , parameter    , dimension(0:3,0:3)                  :: opacity       =reshape(                   &
         &                                                                                [                  &
         &                                                                                 1.0,0.9,0.6,0.3,  &
         &                                                                                 0.9,0.5,0.1,0.0,  &
         &                                                                                 0.6,0.1,0.0,0.0,  &
         &                                                                                 0.3,0.0,0.0,0.0   &
         &                                                                                ],                 &
         &                                                                                [4,4]              &
         &                                                                               )
    integer               , dimension(imageWidth,imageHeight)   :: brightness
    logical               , dimension(imageWidth,imageHeight)   :: isHost
    integer                                                     :: i                , j                    , &
         &                                                         iCenter          , jCenter              , &
         &                                                         countHost        , selected

    ! Find pixels in which the supernova may occur. Neighboring pixels must also be bright, which excludes background stars.
    brightness=sum(pixels,dim=1)/3
    isHost    =.false.
    do j=4,rowMaximum
       do i=4,imageWidth-3
          isHost(i,j)= brightness(i,j) >= brightnessMinimum .and. brightness(i,j) <= brightnessMaximum                &
               &      .and.                                                                                           &
               &       min(brightness(i-1,j),brightness(i+1,j),brightness(i,j-1),brightness(i,j+1)) >= brightnessHost
       end do
    end do
    countHost=count(isHost)
    if (countHost == 0) return
    ! Select one of these pixels at random.
    selected=randomInteger(countHost)
    iCenter =0
    jCenter =0
    do j=1,imageHeight
       do i=1,imageWidth
          if (.not.isHost(i,j)) cycle
          selected=selected-1
          if (selected == 0) then
             iCenter=i
             jCenter=j
          end if
       end do
    end do
    ! Add the supernova.
    do j=jCenter-3,jCenter+3
       do i=iCenter-3,iCenter+3
          associate(opacity_ => opacity(abs(i-iCenter),abs(j-jCenter)))
            pixels(:,i,j)=nint((1.0-opacity_)*real(pixels(:,i,j))+opacity_*real(color))
          end associate
       end do
    end do
    pixels(:,iCenter,jCenter)=255
    return
  end subroutine supernovaAdd

  function colorCode(color,isTrueColor)
    !!{RST
    Return the part of an ANSI escape sequence which selects the given color, either exactly, or as the closest of the 256 colors
    of the standard ``xterm`` palette.
    !!}
    implicit none
    character(len=:), allocatable                 :: colorCode
    integer         , intent(in   ), dimension(3) :: color
    logical         , intent(in   )               :: isTrueColor
    ! The levels of the 6×6×6 color cube.
    integer         , parameter    , dimension(6) :: levels     =[0,95,135,175,215,255]
    integer                        , dimension(3) :: cube
    character(len=16)                             :: code
    integer                                       :: i                                 , gray

    if (isTrueColor) then
       write (code,'("2;",i0,2(";",i0))') color
    else
       do i=1,3
          cube(i)=minloc(abs(levels-color(i)),dim=1)
       end do
       ! Find the closest entry in the 24-step gray ramp, and use it if it is closer than that in the color cube.
       gray=max(0,min(23,nint(real(sum(color)-24)/30.0)))
       if (sum((8+10*gray-color)**2) < sum((levels(cube)-color)**2)) then
          write (code,'("5;",i0)') 232+gray
       else
          write (code,'("5;",i0)') 16+36*(cube(1)-1)+6*(cube(2)-1)+(cube(3)-1)
       end if
    end if
    colorCode=trim(code)
    return
  end function colorCode

end module Display_Banner
