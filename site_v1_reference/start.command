#!/bin/bash
# Double-click (macOS) or run: starts the methodology site and opens it in the browser.
cd "$(dirname "$0")" && python3 serve.py "$@"
