Naming Conventions

1D histograms: Prefix names with h1_ (e.g., h1_zvtx).

2D histograms: Prefix names with h2_ (e.g., h2_eta_phi).

Ntuples: Prefix names with nt_ (e.g., nt_track).

Pointer variables: Append _p to the variable name (e.g., h1_zvtx_p, outputFile_p).

ROOT object names: Do not include the pointer suffix _p in the names of ROOT objects.

Declare all variables and constants in user analysis code with explicit types.
This rule applies to local and shared variables, range-based `for` loop
variables, and `constexpr` constants. The `auto` keyword is prohibited in
these declarations, including forms such as `const auto`, `auto&`, and
`decltype(auto)`.

Apply these conventions consistently to all newly generated code.

