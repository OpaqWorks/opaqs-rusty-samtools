#!/bin/sh
# Inside a fresh system: install, use, remove. Usage: package_test.sh FOLDER
set -e
if command -v dnf > /dev/null; then I="dnf install -y -q"; F=$1/*.rpm; R="dnf remove -y -q"
elif command -v yum > /dev/null; then I="yum install -y -q"; F=$1/*.rpm; R="yum remove -y -q"
else apt-get update -qq; I="apt-get install -y -qq"; F=$1/*.deb; R="apt-get purge -y -qq"; export DEBIAN_FRONTEND=noninteractive; fi
$I $F > /tmp/log 2>&1 || { cat /tmp/log; exit 1; }
cd /tmp; OpaqsRustySamtools version | head -1
printf '@SQ\tSN:c1\tLN:100\nr2\t0\tc1\t9\t60\t4M\t*\t0\t0\tACGT\tIIII\nr1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n' > in.sam
OpaqsRustySamtools sort --no-PG -o o.bam in.sam; OpaqsRustySamtools index o.bam
[ "$(OpaqsRustySamtools view o.bam c1:1-6 | cut -f1)" = r1 ]
[ "$(opsam view o.bam c1:1-6 | cut -f1)" = r1 ]
[ -s /usr/share/doc/opaqs-rusty-samtools/THIRD-PARTY-LICENSES.txt ] || echo "no licence files (this image leaves documents out)"
$R opaqs-rusty-samtools > /tmp/log 2>&1 || { cat /tmp/log; exit 1; }
[ ! -e /usr/bin/OpaqsRustySamtools ] && [ ! -e /usr/bin/opsam ] && [ ! -L /usr/bin/opsam ]; . /etc/os-release; echo "OK: $PRETTY_NAME: installed, used, removed"
