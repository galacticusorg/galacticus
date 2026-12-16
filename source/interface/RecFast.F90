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
Contains a module which provides various interfaces to the :term:`RecFast` code.
!!}

module Interfaces_RecFast
  !!{RST
  Provides various interfaces to the :term:`RecFast` code.
  !!}
  private
  public :: Interface_RecFast_Initialize

contains

  subroutine Interface_RecFast_Initialize(recfastPath,recfastVersion,static)
    !!{RST
    Initialize the interface with RecFast, including downloading and compiling RecFast if necessary.
    !!}
    use :: Display           , only : displayMessage   , verbosityLevelWorking
    use :: File_Utilities    , only : Directory_Make   , File_Exists          , File_Lock         , File_Unlock   , &
          &                           lockDescriptor   , File_Rename
    use :: Error             , only : Error_Report
    use :: Input_Paths       , only : inputPath        , pathTypeTools        , pathTypeDataStatic
    use :: ISO_Varying_String, only : assignment(=)    , char                 , operator(//)      , varying_string, &
         &                            var_str
    use :: System_Command    , only : System_Command_Do, shellEscape
    use :: System_Download   , only : download
    use :: System_Compilers  , only : compiler         , languageFortran      , compilerValidate
    implicit none
    type     (varying_string), intent(  out)           :: recfastPath, recfastVersion
    logical                  , intent(in   ), optional :: static
    integer                                            :: status     , recFastUnit
    character(len=32        )                          :: line       , versionLabel
    type     (varying_string)                          :: command           , pathExe          , &
         &                                                pathPatched       , pathFor          , &
         &                                                pathVersion       , escapedRecfastPath, &
         &                                                escapedPatchSource, escapedPatched   , &
         &                                                pathOriginal      , pathVersionTemporary
    type     (lockDescriptor)                          :: fileLock
    !![
    <optionalArgument name="static" defaultsTo=".false." />
    !!]

    ! Set path.
    recfastPath=inputPath(pathTypeTools)//"RecFast/"
    ! Build the code if the executable does not exist.
    pathExe=recfastPath//"recfast.exe"
    if (.not.File_Exists(pathExe)) then
       call compilerValidate(languageFortran,'RecFast')
       call Directory_Make(recfastPath                              )
       call File_Lock     (pathExe    ,fileLock,lockIsShared=.false.)
       ! Patch the code if not already patched.
       !
       ! Each step here may be interrupted (by a signal sent to the whole process group, say) part way through, and must leave
       ! nothing which a later run could mistake for its completed result. So, the code is downloaded under a temporary name and
       ! moved into place as `recfast.for.original` only once complete, and is never modified. The patched code is then always
       ! made afresh from that original, again under a temporary name, and moved into place as `recfast.for` only once patched.
       ! (Patching `recfast.for` in place would leave it patched, but not marked as such, if interrupted before the marker file
       ! was made, and every later run would then fail in trying to apply the patch a second time.)
       pathPatched=recfastPath//"patched"
       if (.not.File_Exists(pathPatched)) then
          ! Download the code if not already downloaded.
          pathOriginal=recfastPath//"recfast.for.original"
          if (.not.File_Exists(pathOriginal)) then
             block
               type(varying_string), dimension(3) :: urls

               call displayMessage("downloading RecFast code....",verbosityLevelWorking)
               ! Three byte-identical sources are tried in turn. RecFast is distributed under a permissive license, so a copy is
               ! hosted at `users.obs.carnegiescience.edu` and is tried first: the canonical source, `www.astro.ubc.ca`, currently
               ! serves an incomplete certificate chain (its intermediate certificate is not sent), so its identity can not be
               ! verified and downloads from it will fail until that is corrected---placing it first would mean every download
               ! exhausting all retries against it before falling through. It is retained as a fallback, and should be restored to
               ! first place once that is corrected, with an Internet Archive snapshot of it as a final fallback.
               urls(1)=var_str("https://users.obs.carnegiescience.edu/abenson/galacticus/recfast.for"                           )
               urls(2)=var_str("https://www.astro.ubc.ca/people/scott/recfast.for"                                              )
               urls(3)=var_str("https://web.archive.org/web/20250818121544im_/https://www.astro.ubc.ca/people/scott/recfast.for")
               pathFor=pathOriginal//".tmp"
               call download(urls,pathFor,retries=5,retryWait=10)
               if (.not.File_Exists(pathFor)) &
                  & call Error_Report("failed to download RecFast code"//{introspection:location})
               call File_Rename(pathFor,pathOriginal,overwrite=.true.)
             end block
          end if
          call displayMessage("patching RecFast code....",verbosityLevelWorking)
          escapedRecfastPath=shellEscape(recfastPath       )
          escapedPatchSource=inputPath  (pathTypeDataStatic)//"patches/RecFast/recfast.for.patch"
          escapedPatchSource=shellEscape(escapedPatchSource)
          command="cd "//escapedRecfastPath//"; patch -o recfast.for.tmp recfast.for.original < "//escapedPatchSource//" && mv -f recfast.for.tmp recfast.for"
          call System_Command_Do(command,status)
          if (status /= 0) call Error_Report("failed to patch RecFast file 'recfast.for'"//{introspection:location})
          escapedPatched=shellEscape(recfastPath//"patched")
          command="touch "//escapedPatched
          call System_Command_Do(command)
       end if
       call displayMessage("compiling RecFast code....",verbosityLevelWorking)
       ! Compile to a temporary file, and move it into place only once compilation has succeeded. The existence of the executable
       ! is taken to mean that it has been built, so a compiler which is interrupted (by a signal sent to the whole process group,
       ! say) while writing it directly would leave an incomplete (often empty) executable which every later run would then fail
       ! to execute.
       escapedRecfastPath=shellEscape(recfastPath)
       command="cd "//escapedRecfastPath//"; "//compiler(languageFortran)//" recfast.for -o recfast.exe.tmp -O3 -ffixed-form -ffixed-line-length-none"
       if (static_) command=command//" -static"
       command=command//" && mv -f recfast.exe.tmp recfast.exe"
       call System_Command_Do(char(command),status)
       if (status /= 0 .or. .not.File_Exists(pathExe)) &
            & call Error_Report("failed to build RecFast code"//{introspection:location})
       call File_Unlock(fileLock)
    end if
    ! Determine the version.
    pathVersion=recfastPath//'currentVersion'
    call File_Lock(pathVersion,fileLock,lockIsShared=.false.)
    if (.not.File_Exists(pathVersion)) then
       recFastVersion="unknown"
       open(newUnit=recFastUnit,file=char(recfastPath)//"recfast.for",status='old',form='formatted',ioStat=status)
       do while (status == 0)
          read (recFastUnit,'(a)',ioStat=status) line
          if (line(1:2) == "CV" .and. line(4:11) == "Version:") then
             read (line(13:),'(a)') versionLabel
             recFastVersion=trim(versionLabel)
          end if
       end do
       close(recFastUnit)
       ! Write the version to a temporary file and move it into place, so that an interrupted write can not leave an empty or
       ! incomplete version file for later runs to read. (The temporary file name is held in a variable, rather than written as
       ! an expression in the `open` statement, since gfortran does not free the varying_string temporary made for such an
       ! expression in an I/O specifier, which is then reported as a memory leak.)
       pathVersionTemporary=pathVersion//'.tmp'
       open(newUnit=recFastUnit,file=char(pathVersionTemporary),status='replace',form='formatted')
       write (recfastUnit,'(a)') char(recFastVersion)
       close(recFastUnit)
       call File_Rename(pathVersionTemporary,pathVersion,overwrite=.true.)
    else
       open(newUnit=recFastUnit,file=char(pathVersion),status='old',form='formatted')
       read (recfastUnit,'(a)') versionLabel
       close(recFastUnit)
       recFastVersion=trim(versionLabel)
    end if
    call File_Unlock(fileLock)
    return
  end subroutine Interface_RecFast_Initialize

end module Interfaces_RecFast
