# Contributing to Padlock Probe Designer

Thank you for your interest in contributing! This document provides guidelines for contributing to the project.

## Development Setup

```bash
# Clone the repository
git clone https://github.com/nickshakari/padlock-designer.git
cd padlock-designer

# Create a virtual environment
python -m venv .venv
source .venv/bin/activate  # Linux/macOS
# .venv\Scripts\activate   # Windows

# Install in development mode with dev dependencies
pip install -e ".[dev]"
```

## Running Tests

```bash
# Run the full test suite
pytest

# Run with coverage
pytest --cov=core --cov=adapters --cov=qc --cov=export --cov-report=term-missing

# Run a specific test file
pytest tests/test_designer.py -v
```

## Code Style

We follow PEP 8 with type hints throughout. All public functions should have docstrings.

```bash
# Check formatting
ruff check .

# Auto-fix formatting issues
ruff check --fix .
```

## Adding a New Protocol

1. Create a new `ProtocolStrategy` subclass in `core/protocols.py`
2. Register it in the `PROTOCOL_STRATEGIES` dict
3. Add a default preset JSON in `presets/default_presets/`
4. Add tests in `tests/test_protocols.py`
5. Update the `Protocol` enum in `data/models.py`

## Adding a New Transcript Source

1. Create a new adapter in `adapters/` implementing `TranscriptAdapter` (from `adapters/base.py`)
2. Register it in the adapter registry used by `core/pipeline.py`
3. Add tests covering fetch and error handling

## Pull Request Process

1. Fork the repository and create a feature branch
2. Write tests for any new functionality
3. Ensure all tests pass (`pytest`)
4. Update documentation if needed
5. Submit a pull request with a clear description of changes

## Reporting Issues

Use GitHub Issues. Please include:
- Python version and OS
- Steps to reproduce
- Expected vs. actual behavior
- Any error messages or tracebacks
