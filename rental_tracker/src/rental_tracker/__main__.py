"""Allow running the CLI directly via `PYTHONPATH=src python3 -m rental_tracker`."""

from .cli import main

if __name__ == "__main__":
    main()
