.. _manual-sec-editorSetup:

Editor Setup
============

This page describes how to set up an editor for working on Galacticus. The
recommended editor is `Visual Studio Code <https://code.visualstudio.com/>`__,
for which the repository ships a ready-made workspace configuration and a
companion extension. Other editors can be used, but the guidance below on the
embedded languages and on Fortran auto-formatting applies to any editor.

.. _manual-sec-editorVSCode:

Visual Studio Code
------------------

Opening the Galacticus checkout as a workspace folder picks up the configuration
committed under ``.vscode/`` and the language-server configuration in the
repository-root ``.fortls`` file. No manual setup of these is required.

Recommended extensions
~~~~~~~~~~~~~~~~~~~~~~~~

The workspace recommends the extensions below (VSCode offers to install them
when the folder is first opened, via ``.vscode/extensions.json``):

* `Modern Fortran <https://marketplace.visualstudio.com/items?itemName=fortran-lang.linter-gfortran>`__
  (``fortran-lang.linter-gfortran``) — Fortran syntax highlighting, linting, and
  integration with the ``fortls`` language server.
* `Python <https://marketplace.visualstudio.com/items?itemName=ms-python.python>`__
  and `Pylance <https://marketplace.visualstudio.com/items?itemName=ms-python.vscode-pylance>`__
  — for the Python infrastructure under ``python/`` and ``scripts/``.
* `XML <https://marketplace.visualstudio.com/items?itemName=redhat.vscode-xml>`__
  (``redhat.vscode-xml``) — XML editing, plus real-time validation and
  autocompletion of parameter files against the generated
  ``schema/parameters.xsd``. The shipped ``.vscode/settings.json`` wires this up;
  see :ref:`editor-parameter-validation` in the user guide for what the schema
  checks (and what it deliberately does not).
* `YAML <https://marketplace.visualstudio.com/items?itemName=redhat.vscode-yaml>`__
  (``redhat.vscode-yaml``) — for the workflow and configuration files.
* `reStructuredText Syntax highlighting <https://marketplace.visualstudio.com/items?itemName=trond-snekvik.simple-rst>`__
  (``trond-snekvik.simple-rst``) — provides the RST grammar used to highlight the
  embedded docstrings (see below).
* `C/C++ <https://marketplace.visualstudio.com/items?itemName=ms-vscode.cpptools>`__
  (``ms-vscode.cpptools``) — for the handful of C sources.
* `Galacticus <https://marketplace.visualstudio.com/items?itemName=GalacticusOrg.galacticus-code>`__
  (``GalacticusOrg.galacticus-code``) — Galacticus-specific support, described in
  :ref:`manual-sec-editorExtension`.

.. _manual-sec-editorLanguageServer:

Fortran language server
-----------------------

The Modern Fortran extension uses the `fortls <https://fortls.fortran-lang.org/>`__
language server to provide go-to-definition, hover, signature help, and
completion. Install it (together with the ``findent`` indenter) via the
``editor`` optional-dependencies group of the Python package:

.. code-block:: bash

   pip install -e .[editor]

The repository-root ``.fortls`` file points the server at the ``source/``
directory and excludes the build directories. Note that Galacticus generates a
large amount of Fortran at build time (the ``!![ ... !!]`` directives are
expanded by the build scripts, and additional include files are produced under
``work/build``); symbols that only exist in generated code will therefore not be
resolved by the language server, which indexes the un-preprocessed source only.

.. _manual-sec-editorIndentation:

Indentation and formatting
--------------------------

Indentation while typing is handled by the editor's built-in auto-indent. The
Galacticus source is indented with entity bodies (``module`` / ``program`` /
``subroutine`` / ``function``) at two spaces and block constructs (``do`` /
``if`` / ``select`` and similar) at three.

.. warning::

   **Do not run a whole-file Fortran formatter on Galacticus source.** Formatters
   such as ``findent`` and ``fprettify`` do not understand the embedded, non-Fortran
   directive blocks (:ref:`manual-sec-editorEmbedded`): they re-indent the raw
   ``<name>`` / ``<method>`` lines inside ``!![ ... !!]`` blocks and relocate the
   ``!$`` OpenMP sentinels, corrupting the file. For this reason whole-file
   formatting is disabled in the committed ``.vscode/settings.json``.

If you want to re-indent a hand-selected region of *pure* Fortran (containing no
embedded directive or docstring blocks), you can run ``findent`` on that
selection only. The flags that reproduce the Galacticus style are:

.. code-block:: bash

   findent -i3 -r2 -m2 --openmp=0

where ``-i3`` sets the indent for block constructs, ``-r2`` the indent for
procedure bodies, ``-m2`` the indent for module bodies, and ``--openmp=0``
leaves the ``!$`` sentinels untouched.

.. _manual-sec-formatterPolicy:

.. important::

   **Current policy: run** ``formatModuleUses.py`` **and**
   ``formatDeclarations.py`` **only with the** ``--base`` **option**, which
   formats just the statements that your change touches (see
   :ref:`manual-sec-formatChangedLines`). Without it they rewrite the whole
   file, which only the maintainers do, when needed. Check the result with
   ``git diff``, and adjust it by hand where another layout reads better. The
   formatting checks in the pre-commit hook and on pull requests are advisory
   (see :ref:`manual-sec-formattingAdoption`), and a follow-up ``style(...)``
   commit that realigns a file you changed is normal.

.. _manual-sec-formatChangedLines:

Formatting only what a change touches
-------------------------------------

Both formatters rewrite a whole file by default, which buries a small change among unrelated ones. With ``--base``, they format
only the statements that contain a changed line:

.. code-block:: bash

   ./scripts/aux/formatModuleUses.py   --base origin/master --no-backup source/path/to/file.F90
   ./scripts/aux/formatDeclarations.py --base origin/master --no-backup source/path/to/file.F90

A line is changed if it differs, by more than its spacing, from the merge base of the given commit and ``HEAD``. Uncommitted
changes count, as does every line of a file which git does not track. Changed statements are fitted into the columns that the rest
of their block already uses, whatever layout that is. If something does not fit, its column is widened and the other lines of that
block are shifted to match, by adding spaces only. Nothing outside of the block changes. Runs of statements separated only by
comments, blank lines or preprocessor directives are one block if they are laid out in the same way. A block in which every
statement is new is laid out as described in :ref:`manual-sec-styleConventions`.

Statements with a trailing comment, with an initializer that spans several lines, or with a generic programming placeholder are not
rewritten, only shifted with their block. The ``--check`` option works in this mode too, and the same safety checks apply.

.. _manual-sec-formatModuleUses:

Formatting module ``use`` blocks
--------------------------------

Unlike the general-purpose formatters warned against above, ``formatModuleUses.py``
understands Galacticus source and is safe to run on a whole file. It rewrites
``use`` blocks into the layout described in :ref:`manual-sec-styleConventions`
and leaves everything else in the file — including embedded directive and
docstring blocks — byte for byte unchanged:

.. code-block:: bash

   ./scripts/aux/formatModuleUses.py source/path/to/file.F90

The original is kept as ``file.F90~`` (change the extension with ``--suffix``, or
suppress the backup with ``--no-backup``). Pass ``--check`` to report whether a
file would be reformatted without modifying it; it exits with status 1 if so,
which makes it usable as a pre-commit or continuous-integration check.

Run it with ``--base`` after any edit that adds, removes, or renames imported
symbols, rather than realigning the columns by hand. Only the maintainers run it
on a whole file (see :ref:`the formatter policy <manual-sec-formatterPolicy>`).

The script refuses to write unless three conditions hold: parsing the file and
writing it straight back out reproduces it exactly; re-parsing its own output
yields the same set of symbols imported from each module under each
preprocessor condition; and the file's preprocessor conditionals balance the
same way before and after. A file that fails the first check contains something
the parser cannot represent, and is left untouched rather than rewritten on a
guess. The last is a whole-file text comparison rather than a check on the
parse, because the failure it guards against is invisible to the parse: the
structure round-trips perfectly and it is the interleaving of a rebuilt ``use``
block with the code around it that goes wrong.

.. note::

   Reformatting sorts the imported symbols alphabetically and merges repeated
   ``use`` statements for the same module, so a file that has not been formatted
   before may change by more than alignment alone.

.. _manual-sec-formatDeclarations:

Formatting variable declarations
--------------------------------

``formatDeclarations.py`` is the companion tool for declaration blocks. It
rewrites runs of declarations into the column layout described in
:ref:`manual-sec-styleConventions`, and like ``formatModuleUses.py`` leaves the
rest of the file untouched:

.. code-block:: bash

   ./scripts/aux/formatDeclarations.py source/path/to/file.F90

It takes the same ``--suffix``, ``--no-backup`` and ``--check`` options, and
refuses to write unless the file round-trips exactly and its own output
re-parses to the same declarations — same intrinsic type, type-spec, attribute
set, variables and initializers. Attribute *order* is excluded from that
comparison, since the tool sets that order itself.

Two kinds of statement are deliberately left alone. Third-party code under
``source/external/`` is skipped entirely, so that it can still be compared
against its upstream original; pass ``--include-external`` to override. And a declaration whose
initializer is too large to fit the line-length ruler — a ``reshape([...])``
data table, say — is written back exactly as it was, because the parser has
already joined away the continuation lines its author used and re-emitting it
would collapse the table onto one enormous line.

.. note::

   Reformatting reorders attributes into the canonical order and splits
   declarations of more than two variables across rows, so a file that has not
   been formatted before may change by more than alignment alone.

.. _manual-sec-formattingAdoption:

How the formatting is rolled out
--------------------------------

The source tree has deliberately *not* been reformatted in one sweep. Doing so
would have rewritten around 1500 files at once, wrecking ``git blame`` and
conflicting with every branch open at the time. Instead the tree converges on
the house style file by file as it is worked on: both the pre-commit hook and
the *Check-Source-Formatting* job on pull requests run the formatters in
``--check`` mode over the files a change touches, and report what differs.

Both are **advisory** — neither blocks a commit or fails a pull request. Since
most files still predate the formatters, blocking would force the first change
to any of them to carry a whole-file reformat in the same commit, mixed in with
the substantive change. Reporting instead leaves the choice of when to reformat
with the maintainers. Both checks look at the whole file, so they also report
lines which you did not change: you can ignore those.

A reformat of a whole file (made only by the maintainers; see
:ref:`the formatter policy <manual-sec-formatterPolicy>`) is a commit of its own, so that reviewers can
read the reformatting and the substantive change apart:

.. code-block:: bash

   ./scripts/aux/formatModuleUses.py  source/path/to/file.F90
   ./scripts/aux/formatDeclarations.py source/path/to/file.F90
   git commit -m "style(...): format <file>"

A file that either tool declines to process is reported as a warning rather
than a failure, and needs no action — see
:ref:`manual-sec-formatDeclarations` for the statements the tools leave alone.

.. _manual-sec-editorEmbedded:

Embedded languages in Fortran source
------------------------------------

Galacticus ``.F90`` files embed two non-Fortran languages inside ``!!`` comment
markers, both expanded by the build/documentation tooling:

* ``!![ ... !!]`` — **XML** directive blocks (for example ``<functionClass>``,
  class implementation registrations, ``<inputParameter>``, and many others).
* ``!!{RST ... !!}`` — **reStructuredText** docstrings, including inline
  ``:math:`` (LaTeX), ``:term:``, and ``:ref:`` roles. These docstrings are
  extracted at documentation-build time by ``scripts/doc/extractDocsRST.py`` to
  produce the physics pages of this manual.

The :ref:`Galacticus extension <manual-sec-editorExtension>` highlights both of
these blocks with the appropriate language grammar.

.. _manual-sec-editorExtension:

The Galacticus extension
------------------------

The ``GalacticusOrg.galacticus-code`` extension
(`source <https://github.com/galacticusorg/galacticus-code>`__) adds
Galacticus-specific support:

* **Embedded syntax highlighting** of the XML and RST blocks described in
  :ref:`manual-sec-editorEmbedded`.
* **Open Documentation for functionClass** — a command (also on the ``.F90``
  editor right-click menu, and in the Command Palette as
  ``Galacticus: Open Documentation for functionClass``, or the keybinding
  ``Ctrl+K Ctrl+G`` / ``Cmd+K Cmd+G`` while a ``.F90`` file is focused) that opens
  the online documentation for the class defined in the current file. It
  recognizes both a ``functionClass`` base class and a concrete implementation,
  and deep-links to the family page at the corresponding ``physics-<name>``
  anchor. The base URL is configurable via the ``galacticus.docsBaseUrl`` setting.
