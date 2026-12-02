#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
dotnet_command="${DOTNET:-dotnet}"
artifacts_path="$PWD/artifacts"
mkdir -p "$artifacts_path"
"$dotnet_command" test tests/Chevie.Tests -c Release -m:1 -nr:false -p:UseSharedCompilation=false
"$dotnet_command" pack src/Chevie -c Release --no-restore -o "$artifacts_path" -m:1 -nr:false -p:UseSharedCompilation=false
"$dotnet_command" test tests/Chevie.Tests -c Release -m:1 -nr:false -p:UseSharedCompilation=false \
  -p:UsePackedChevie=true -p:RestoreAdditionalProjectSources="$artifacts_path" \
  -p:RestorePackagesPath="$artifacts_path/packages"
"$dotnet_command" run --project examples/QuickStart -c Release \
  -p:RestoreAdditionalProjectSources="$artifacts_path" -p:RestorePackagesPath="$artifacts_path/packages" \
  -p:UseSharedCompilation=false
