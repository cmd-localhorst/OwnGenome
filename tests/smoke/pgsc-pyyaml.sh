#!/bin/sh
m=$(find / -xdev -path '*/PyYAML-*.dist-info/METADATA' 2>/dev/null | head -n 1)
sed -n 's/^Version: //p' "$m" > version.txt
interpreter=python
i=$(readlink -f "$(command -v "$interpreter")")
w="${i%/bin/*}/lib/${i##*/}/site-packages/yaml/__init__.py"
if [ -n "$i" ] && [ -f "$w" ]; then
  printf '%s\n' "$w"
fi > module.txt
