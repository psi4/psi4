.. #
.. # @BEGIN LICENSE
.. #
.. # Psi4: an open-source quantum chemistry software package
.. #
.. # Copyright (c) 2007-2026 The Psi4 Developers.
.. #
.. # The copyrights for code used from other parties are included in
.. # the corresponding files.
.. #
.. # This file is part of Psi4.
.. #
.. # Psi4 is free software; you can redistribute it and/or modify
.. # it under the terms of the GNU Lesser General Public License as published by
.. # the Free Software Foundation, version 3.
.. #
.. # Psi4 is distributed in the hope that it will be useful,
.. # but WITHOUT ANY WARRANTY; without even the implied warranty of
.. # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
.. # GNU Lesser General Public License for more details.
.. #
.. # You should have received a copy of the GNU Lesser General Public License along
.. # with Psi4; if not, write to the Free Software Foundation, Inc.,
.. # 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
.. #
.. # @END LICENSE
.. #

.. include:: autodoc_abbr_options_c.rst

.. _`sec:prog_lsp`:

C++ code navigation with the clangd language server
===================================================

.. sectionauthor:: `Austin Wallace <mailto:50717545+Awallace3@users.noreply.github.com>`_
.. sectionauthor:: `Nathan Gillispie <mailto:nwgllspe@memphis.edu>`_

Code editor features like go-to-definition, find-references, hover
documentation, and live diagnostics are provided by a *language server*, a
separate program that analyzes the code and answers the editor's queries. For
C++, the language server must know exactly how each source file is compiled:
which flags, which defines, and which include directories. CMake records this
for every |PSIfour| source file in a file named ``compile_commands.json``. When
a language server cannot find that file, it falls back to guessing. For a codebase
the size of |PSIfour|, that fallback behavior yields poor results (e.g. slow and
CPU-intensive searches or spurious diagnostics). Pointing the language server
at ``compile_commands.json`` is the single most important step in getting
reliable C++ code navigation.

For |Psifour|, configuring the language server has some steps you may not expect.
This page sets up `clangd <https://clangd.llvm.org/>`__, the LLVM project's
C++ language server, using the compilation database from a |PSIfour| build.
Sections :ref:`1 <sec:lsp_install>` through :ref:`5 <sec:lsp_trouble>`
configure clangd itself and apply to any editor that speaks the Language
Server Protocol. Section :ref:`6 <sec:lsp_neovim>` gives the editor
configuration for Neovim, the setup tested here. Section :ref:`7
<sec:lsp_python>` is optional: it generates type stubs so that Python language
servers can see the compiled ``psi4.core`` module.

Tested on Arch Linux with Neovim 0.11.6 and clangd 22.1.8.

.. _`sec:lsp_install`:

1. Install clangd
-----------------

Any reasonably recent clangd works. You do not need a conda-installed one.

.. code-block:: bash

   # Arch
   sudo pacman -S clang            # provides /usr/bin/clangd
   # Debian/Ubuntu
   sudo apt install clangd
   # conda, if you prefer to keep it in the environment
   conda install -c conda-forge clang-tools

A system clangd works with a conda-compiled build. ``compile_commands.json``
records the compiler by its full, target-prefixed path (e.g.,
``$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-c++``), and clangd uses that path to
locate the conda toolchain's standard-library headers.

.. _`sec:lsp_ccdb`:

2. Generate ``compile_commands.json``
-------------------------------------

|PSIfour|'s CMake generates ``compile_commands.json`` by default; it contains
one entry for each ``psi4/src/**/*.cc`` file, with the full compile command.

We recommend configuring with CMake unity builds turned off. With unity builds
on, source files are compiled in concatenated batches, so a ``.cc`` file that
is missing an ``#include`` can still compile, and the language server's view
of that file will not match what you are editing.

.. code-block:: bash

   cmake -S . -B objdir -G Ninja -Dpsi4_CMAKE_UNITY_BUILD=OFF -Dpsi4_l2intf_UNITY_BUILD_BATCH_SIZE=1
   cmake --build objdir

Run ``cmake`` from inside the same activated environment you build in.

**Psi4 is a superbuild, so the compilation database is not at the top of the objdir.** It
is written only for the core project, at

::

   <objdir>/psi4-core-prefix/src/psi4-core-build/compile_commands.json

where ``<objdir>`` is the build directory passed to ``cmake -B``. With unity
builds off, it covers the ~1200 psi4-core translation units. Bundled externals
under ``external/`` are not included; their installed headers are still found
through the ``-isystem`` flags recorded in the database.

Optionally, symlink the database into the repository root, where clangd looks
for it by default:

.. code-block:: bash

   ln -sfn "<objdir>/psi4-core-prefix/src/psi4-core-build/compile_commands.json" \
           compile_commands.json

CMake updates the database in place when the build configuration changes, so
the symlink needs recreating only when you switch build directories.

.. _`sec:lsp_clangd`:

3. Add ``.clangd`` to the Psi4 root
-----------------------------------

The ``.clangd`` file configures clangd for the project (see the `full list of
options <https://clangd.llvm.org/config>`__). Two settings matter here:
``CompilationDatabase`` tells clangd where ``compile_commands.json`` is, and
``CommentFormat: Doxygen`` renders |PSIfour|'s Doxygen-style comments as
formatted hover documentation. If you made the root symlink above, use

.. code-block:: yaml

   CompileFlags:
     CompilationDatabase: .
   Documentation:
     CommentFormat: Doxygen

Otherwise, name the directory explicitly:

.. code-block:: yaml

   CompileFlags:
     CompilationDatabase: <objdir>/psi4-core-prefix/src/psi4-core-build
   Documentation:
     CommentFormat: Doxygen

Relative paths in ``.clangd`` are resolved against the location of the
``.clangd`` file, not the editor's working directory. As a result, clangd
behaves identically whether you open your editor at the repository root or in a
subdirectory such as ``psi4/src``. Also, ``.clangd``, ``compile_commands.json``,
and ``.cache/`` can be copied unchanged into other git worktrees.

.. _`sec:lsp_verify`:

4. Verify the setup
-------------------

Before configuring an editor, check that clangd finds the database and can
parse a file:

.. code-block:: bash

   clangd --check=psi4/src/psi4/libmints/molecule.cc

Look for the line

::

   Loaded compilation database from .../psi4-core-build/compile_commands.json

If you instead see ``Failed to find compilation database``, clangd has fallen
back to guessing, and the results will be poor; revisit
:ref:`step 2 <sec:lsp_ccdb>` and :ref:`step 3 <sec:lsp_clangd>`.

**The error count on the last line may be ignored.** Real problems appear as
``error:`` or ``fatal error:`` lines. On a healthy file, ``--check`` can still
report something like ``All checks completed, 43 errors``, because the count
includes failures of clangd's trial "Extract to Function" refactorings.

Once an editor starts clangd, it indexes all translation units in the
background, writing the index to ``.cache/clangd/index`` at the project root
(~19 MB for |PSIfour|). This takes a few minutes. Hover, diagnostics, and
navigation within a file work immediately; go-to-definition and
find-references across files become complete once indexing finishes.

.. _`sec:lsp_trouble`:

5. Troubleshooting
------------------

The fixes below are clangd command-line options or environment changes. How to
pass them depends on your editor; for Neovim, add them to ``cmd`` in
:ref:`step 6 <sec:lsp_neovim>`.

**Headers not found / <vector> missing.** clangd could not locate the
toolchain from the compiler path in the database, usually because the database
records a bare ``c++`` or ``cc``. Allow clangd to run the real compiler to
query its system include paths:

.. code-block:: none

   --query-driver=/usr/bin/g++,$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-c++

This is unnecessary when the database records the target-prefixed conda
compiler.

**clangd crashes or fails to start inside an activated conda environment.** A
system clangd will load conda's LLVM libraries if ``LD_LIBRARY_PATH`` points
into the environment. Check with ``ldd $(which clangd) | grep LLVM``; if it
resolves to ``$CONDA_PREFIX/lib/libLLVM.so.*`` rather than ``/usr/lib``, either
start your editor outside the environment or launch clangd with
``LD_LIBRARY_PATH`` unset (``env -u LD_LIBRARY_PATH /usr/bin/clangd ...``).

**Completions look plausible but wrong; diagnostics reference the wrong
flags.** The database is stale. Confirm the root symlink still resolves
(``readlink -f compile_commands.json``), and rebuild if the objdir is gone.

**Do not pass a relative -\-compile-commands-dir.** It is resolved against the
editor's working directory, and an invalid path silently falls back to
searching parent directories. Prefer ``.clangd``. Note that the command-line
flag overrides ``CompilationDatabase`` if both are set.

.. _`sec:lsp_neovim`:

6. Configure Neovim (>= 0.11)
-----------------------------

Neovim 0.11 includes a built-in LSP client configured with
``vim.lsp.config``. (Earlier versions can use the external ``nvim-lspconfig``
plugin.)

.. code-block:: lua

   vim.lsp.config("clangd", {
     cmd = {
       "clangd",
       "-j=8",                              -- threads for background indexing
       "--background-index-priority=low",   -- plz don't explode my CPU on first index
       "--header-insertion=never",          -- don't insert #includes with completions
     },
     filetypes = { "c", "cpp" },
     root_markers = { ".clangd", "compile_commands.json", ".git" },
   })

   vim.lsp.enable("clangd")

Give ``cmd`` an absolute path to clangd if it is not on :envvar:`PATH` when
Neovim starts. Keep all three root markers: with only ``.clangd``, a checkout
that lacks that file gets no project root, and clangd runs in single-file
mode. (``.git`` is a *file* in git worktrees; marker matching handles that.)

To confirm that clangd loaded the database from within Neovim, look for the
``Loaded compilation database`` line of :ref:`step 4 <sec:lsp_verify>` in
``:LspLog``.

Keymaps
~~~~~~~

Neovim 0.11 binds most LSP actions by default when a server attaches: ``K``
(hover), ``grn`` (rename), ``gra`` (code action), ``grr`` (references),
``gri`` (implementation), ``gO`` (document symbols), and ``[d`` / ``]d``
(previous/next diagnostic). Add whatever else you want, for example:

.. code-block:: lua

   vim.api.nvim_create_autocmd("LspAttach", {
     group = vim.api.nvim_create_augroup("UserLspConfig", { clear = true }),
     callback = function(ev)
       local opts = { buffer = ev.buf }
       vim.keymap.set("n", "gd", vim.lsp.buf.definition,
         vim.tbl_extend("force", opts, { desc = "Go to definition" }))
       vim.keymap.set("n", "gl", vim.diagnostic.open_float,
         vim.tbl_extend("force", opts, { desc = "Show line diagnostics" }))
       vim.keymap.set("n", "dl", vim.diagnostic.setloclist,
         vim.tbl_extend("force", opts, { desc = "Open diagnostic list" }))
     end,
   })

.. _`sec:lsp_python`:

7. Optional: Python completion for the compiled ``psi4.core`` module
--------------------------------------------------------------------

clangd covers only C++. On the Python side, ``psi4.core`` is a compiled
pybind11 extension (a shared object), so a Python language server sees no
methods, signatures, or docstrings for it. The fix is a set of Python type
stubs (``.pyi``) generated from the built extension. The steps below use
`basedpyright <https://docs.basedpyright.com/>`__ as the Python language
server.

Generate stubs with pybind11-stubgen
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Build ``psi4-core`` first so that ``<objdir>/stage/lib/psi4/core*.so`` exists.
Using the same Python interpreter that CMake selected for the build, install
the tools:

.. code-block:: bash

   python -m pip install pybind11-stubgen basedpyright

``pybind11-stubgen`` runs ``import psi4.core``, which loads the full ``psi4``
package, so the staged tree must be on ``PYTHONPATH``. As in
:ref:`faq:add_tests`:

.. code-block:: bash

   eval $(<objdir>/stage/bin/psi4 --psiapi)

If the import fails with a datadir error, set ``PSIDATADIR`` explicitly:

.. code-block:: bash

   export PSIDATADIR="<objdir>/stage/share/psi4"

Generate the stubs beside the extension:

.. code-block:: bash

   pybind11-stubgen -o "<objdir>/stage/lib" psi4.core

This writes ``<objdir>/stage/lib/psi4/core.pyi``. **Re-run it after changing
any C++ bindings.** Alternatively, to keep the stubs out of the build tree,
write them to ``.typings/`` at the repository root:

.. code-block:: bash

   pybind11-stubgen -o .typings psi4.core

The stubs describe only the API exported by pybind11. Attributes that
|PSIfour| attaches to ``psi4.core`` classes at import time from Python (common
in ``python_helpers.py`` and the NumPy helpers on ``Matrix``) do not appear in
them.

Point basedpyright at the stubs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Add a ``pyrightconfig.json`` at the repository root. With the stubs beside
the extension, the staged path is all basedpyright needs:

.. code-block:: json

   {
     "extraPaths": ["<objdir>/stage/lib"],
     "typeCheckingMode": "basic"
   }

If the stubs are in ``.typings/``, also add ``"stubPath": ".typings"``.

In Neovim, enable basedpyright alongside clangd
(``vim.lsp.enable("basedpyright")``, with a ``vim.lsp.config`` entry as in
:ref:`step 6 <sec:lsp_neovim>`). After regenerating the stubs, run
``:LspRestart`` so the server re-reads them.
