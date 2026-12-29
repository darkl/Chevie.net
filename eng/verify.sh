#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
dotnet_command="${DOTNET:-dotnet}"
artifacts_path="$PWD/artifacts"
mkdir -p "$artifacts_path"
package_cache=$(mktemp -d "$artifacts_path/package-test.XXXXXX")
trap 'rm -rf -- "$package_cache"' EXIT
export DOTNET_PROCESSOR_COUNT="${DOTNET_PROCESSOR_COUNT:-1}"
"$dotnet_command" test tests/Chevie.Tests -c Release -m:1 -nr:false -p:UseSharedCompilation=false
"$dotnet_command" pack src/Chevie -c Release --no-restore -o "$artifacts_path" -m:1 -nr:false -p:UseSharedCompilation=false
"$dotnet_command" test tests/Chevie.Tests -c Release -m:1 -nr:false -p:UseSharedCompilation=false \
  -p:UsePackedChevie=true -p:RestoreAdditionalProjectSources="$artifacts_path" \
  -p:RestorePackagesPath="$package_cache"
for example_name in QuickStart GSpClasses GSpCharacters GSpValues GSpSelection PGSpSelection PSpSelection SpCharacteristicTwoCatalog SpCharacteristicTwoValues GSpCharacteristicTwoValues ProjectiveSymplecticCharacteristicTwo OOddSelection GOOddValues OEvenClasses OEvenCharacters OEvenValues GSOClasses GSOCharacters GSOValues GOClasses GOCharacters GOValues PGOSelection PSOSelection PSOImageSelection POImageSelection SpinOrbits SpinProjections SpinFusion SpinCharacters SpinVectorValues; do
  "$dotnet_command" run --project "examples/$example_name" -c Release \
    -p:RestoreAdditionalProjectSources="$artifacts_path" -p:RestorePackagesPath="$package_cache" \
    -p:UseSharedCompilation=false
done
