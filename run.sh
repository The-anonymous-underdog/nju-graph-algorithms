#!/bin/sh
set -eu
project_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python_command=${PYTHON:-}
if [ -z "$python_command" ]; then
    if python3 -c 'import sys; sys.exit(sys.version_info<(3,11))' >/dev/null 2>&1; then
        python_command=python3
    else
        python_command=python
    fi
fi
exec "$python_command" "$project_dir/run.py" "$@"
