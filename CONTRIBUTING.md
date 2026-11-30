# Contributing to InflationEasy

## Scope

Contributions are welcome for bug fixes, performance improvements, documentation, and new examples.

## Development Setup

1. Clone the repository.
2. Build the code:

```bash
make
```

3. Run a short simulation:

```bash
./inflation_easy
```

Before changing numerical or physical modules, read [`DEVELOPER_GUIDE.md`](DEVELOPER_GUIDE.md) for the cross-file conventions that must remain consistent.

## Pull Request Guidelines

- Keep pull requests focused on one logical change.
- Preserve physical conventions and output formats unless a change is explicitly intended.
- Update documentation when behavior, parameters, or outputs change.
- Include a short validation note describing what was run and what changed.
- For evolution, integrator, output, or parameter-handling edits, run `make test` and summarize the result.
- For spatial-operator edits, run `make test-spatial` and verify all three supported orders.
- Before a release, also run `make test-sanitizers` and `make test-release`.

## Style

- Use C++17 and indent each block and unbraced control-flow body by four spaces.
  Keep namespace members at the namespace declaration’s indentation. Wrapped
  expressions can use a continuation indent or align with the preceding arguments.
- Aim for 100 columns, including indentation. Use up to 120 when a numerical expression
  or table row is clearer on one line. Run `make check-style` to check the ceiling
  as well as leading tabs and repeated blank lines across C++ sources, headers, and tests.
- In C++, use one blank line to separate logical sections. Avoid consecutive blank lines
  and blank lines just inside function or control-flow braces.
- Favor clear, deterministic behavior over micro-optimizations.
- Keep comments concise and specific to non-obvious logic.

## Reporting Issues

When opening an issue, include:

- Platform and compiler version.
- Active `parameters.h` settings (or a minimal subset).
- Exact command run and relevant logs (`results/output.txt`, `results/info.dat`).
