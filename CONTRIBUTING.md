# Contributing

Use Python 3.10 or newer. Run the tests from the repository root before opening a pull request.

```powershell
python -B -m unittest discover -s tests -v
```

For the same lint check as CI, install the development tool in a virtual environment and run it.

```powershell
python -m pip install ruff==0.11.13
python -m ruff check .
```

When changing CLI behavior, update the README and include a test that runs the affected command. Use short synthetic sequences for test inputs.
