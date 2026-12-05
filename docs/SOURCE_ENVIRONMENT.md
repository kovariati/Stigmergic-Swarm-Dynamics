# Environment provenance

The supplied scientific environment is CPython 3.13 on Linux x86_64 with the direct numerical and OpenDSS pins in `requirements.txt`. The supplied optional rendering pins were PyMuPDF 2.2 and Pillow 13.0.0; their availability was not established here. `requirements-render.txt` instead records the versions present in the packaging environment. The lock file is a direct dependency list, not a fully resolved environment lock. OpenDSS runtime availability and complete cold regeneration are not claimed by the packaging audit.
