# Scope

These instructions apply to the analysis user environment. Maintain the
shared documents in the separate system development environment and distribute
approved versions to users.

## Reference documents

At the start of a new session, Read the following English Markdown references.

- `../nDST_reference.md` (source: `nDST_contents.docx`)
- `../sPHENIX_detector_reference.md` (source: `sPHENIX_detector.pdf`)
- `../systems_reference.md` (guide to the SYSTEM source code and its analysis interface)
-  `../physics_constants.md` (physics constants, icluding mass of particles)
-  `../coding_convention.md` (coding convention)

Treat all project Markdown files, source documents, and project instructions
as read-only in this environment. Do not create, edit, replace, rename, or
delete these files, even if the user asks you to. This rule applies to every
request in this environment.

If a reference is missing or its source has a later modification time, report
the issue to the user and ask them to obtain an approved reference from the
system maintainer. Wait for that reference before implementing any part that
depends on it.

## Analysis requests

Implement the user's analysis specification by editing only these C++ files.

- `INTT_Calo_trkUser.cpp`
- `INTT_Calo_trkUser.h`


Modify an analysis launch script (.sh file) only when explicitly requested.
Users (students) run the analysis themselves. Codex must not run the analysis or
its launch scripts.

If a requirement in the analysis specification document is ambiguous and the
choice could affect the analysis results, ask the user (student) before
implementing that part. For example, if the range of a histogram axis is not
given, ask the range. If a requirement is inconsistent with the contents of
Markdown references, ask the user before implementing that part.

### Pre-implementation confirmation

Before making any changes for an nDST analysis, send the user a brief
confirmation after reading all three references listed above. Name each
reference and confirm that you have read it. If a reference is missing or its
source is newer, follow the reference-document instructions above.

In the same confirmation, state that the analysis implementation will edit
only `INTT_Calo_trkUser.h` and `INTT_Calo_trkUser.cpp`. Describe what you plan
to put in each file for the requested analysis, following the organization
below. For any histograms or trees the analysis will produce, identify what
will be created in `INTT_Calo_trkUser_Init()`, filled in
`INTT_Calo_trkUser()`, and written in `INTT_Calo_trkUser_End()`.

### User analysis code organization

- In `INTT_Calo_trkUser.h`, put user analysis function declarations and
  definitions of types, constants, and shared analysis variables, including
  histogram and tree pointers.
- In `INTT_Calo_trkUser.cpp`, implement the user analysis functions and
  define their local variables. Create histograms and trees in
  `INTT_Calo_trkUser_Init()`, fill them in `INTT_Calo_trkUser()`, and write
  them in `INTT_Calo_trkUser_End()`.
- Use `inline` for shared variable definitions in the header and
  `inline constexpr` for compile-time constants.

### Comments in user analysis code

Add or update brief English comments in both `INTT_Calo_trkUser.h`
and `INTT_Calo_trkUser.cpp` when implementing or revising an analysis.

- In the header, add a short comment before each group of analysis
  definitions to explain its purpose. For example:
  `// Histograms for the vertex Z analysis.`
- At the top of the source file, summarize in one or two lines what
  the analysis measures and what it writes out.
- In the source file, add short comments before the main blocks that
  initialize, fill, and write histograms or trees. Before a fill block,
  describe what gets filled and mention any selection that affects which
  entries are recorded.
- Comment at the level of a group of definitions or a block of code.
  Keep comments consistent with the implementation.
