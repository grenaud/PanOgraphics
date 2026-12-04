#!/usr/bin/env bash
# Builds PanOgraphics.jar using only a JDK (javac/jar on the PATH, or a runtime that ships jdk.compiler and jdk.jartool).
set -euo pipefail
cd "$(dirname "$0")"
rm -rf build && mkdir -p build/classes
if command -v javac >/dev/null; then JAVAC=(javac); else JAVAC=(java -m jdk.compiler/com.sun.tools.javac.Main); fi
if command -v jar >/dev/null; then JAR=(jar); else JAR=(java -m jdk.jartool/sun.tools.jar.Main); fi
"${JAVAC[@]}" --release 17 -encoding UTF-8 -d build/classes $(find src -name '*.java')
(cd src && find . -type f ! -name '*.java' -exec cp --parents {} ../build/classes/ \;)
"${JAR[@]}" --create --file PanOgraphics.jar --main-class panographics.Main -C build/classes .
echo "Built $(pwd)/PanOgraphics.jar — run with: java -jar PanOgraphics.jar [graph.gbz|graph.gfa]"
