"""A failed transport is excluded even when its last CSV window was complete."""
from pathlib import Path


def require_valid(folder):
    marker = Path(folder) / 'INVALID_CASE.json'
    # The existence of the marker is decisive, even if the write was interrupted.
    if marker.exists():
        raise ValueError(f'INVALID CASE: top contact. Exclude the entire run and inspect {marker}')

