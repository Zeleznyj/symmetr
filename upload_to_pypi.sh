#!/bin/bash

# Exit immediately if a command exits with a non-zero status
set -e

# 1. Parse the token file safely
TOKEN_FILE="./pypi_token"

if [ ! -f "$TOKEN_FILE" ]; then
    echo "Error: Token file '$TOKEN_FILE' not found." >&2
    exit 1
fi

# Extract the password string after 'password: '
TWINE_USERNAME="__token__"
TWINE_PASSWORD=$(grep -E '^password:' "$TOKEN_FILE" | sed 's/^password:[[:space:]]*//')

if [ -z "$TWINE_PASSWORD" ]; then
    echo "Error: Could not extract PyPI token password from $TOKEN_FILE." >&2
    exit 1
fi

# Export them so Twine automatically picks them up
export TWINE_USERNAME
export TWINE_PASSWORD

# 2. Build and upload
echo "Cleaning old distributions..."
rm -f dist/*

echo "Building wheels and source distribution..."
# Note: consider switching to 'python3 -m build' in the future as setup.py is deprecated
python3 setup.py sdist bdist_wheel

echo "Uploading to PyPI..."
python3 -m twine upload dist/*

echo "Upload complete!"
