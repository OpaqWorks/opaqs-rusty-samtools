#!/bin/bash
# Makes the .deb and the .rpm of a release from its Linux tar.gz: the same program file, no new build.
# Usage: packages.sh VERSION TARBALL OUT
set -euo pipefail
V=$1; TAR=$(realpath "$2"); mkdir -p "$3"; OUT=$(realpath "$3"); N=opaqs-rusty-samtools
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; export SOURCE_DATE_EPOCH=1798416000
tar -xzf "$TAR" -C "$W"; S=$W/OpaqsRustySamtools-$V; (cd "$S" && sha256sum -c SHA256SUMS.txt)
TEXT="samtools 1.25 translated to pure Rust (independent project)"
ABOUT="A port of samtools 1.25 and of the parts of htslib it needs to the Rust language.
 Commands, options and output are those of samtools 1.25; the differences are listed at
 https://github.com/OpaqWorks/opaqs-rusty-samtools
 The program is called OpaqsRustySamtools, or opsam for short, and does not touch an
 installed samtools.
 It is not made or endorsed by the authors of samtools and htslib, whose work it is based
 on. It is not a medical device."

# .deb
D=$W/deb; install -Dm755 "$S/OpaqsRustySamtools" "$D/usr/bin/OpaqsRustySamtools"; ln -s OpaqsRustySamtools "$D/usr/bin/opsam"
for f in LICENSE LICENSE-samtools LICENSE-htslib THIRD-PARTY-LICENSES.txt README.txt; do install -Dm644 "$S/$f" "$D/usr/share/doc/$N/$f"; done
{ echo "Source: https://github.com/OpaqWorks/$N"; echo; cat "$S/LICENSE"; echo; cat "$S/THIRD-PARTY-LICENSES.txt"; } > "$D/usr/share/doc/$N/copyright"
mkdir "$D/DEBIAN"; cat > "$D/DEBIAN/control" <<C
Package: $N
Version: $V
Architecture: amd64
Maintainer: Opaq <292795265+OpaqWorks@users.noreply.github.com>
Installed-Size: $(du -sk "$D/usr" | cut -f1)
Depends: libc6 (>= 2.28), libgcc-s1 | libgcc1
Section: science
Priority: optional
Homepage: https://github.com/OpaqWorks/$N
Description: $TEXT
 $ABOUT
C
find "$D" -exec touch -hd @$SOURCE_DATE_EPOCH {} +
dpkg-deb --root-owner-group -Zxz --build "$D" "$OUT/${N}_${V}_amd64.deb"

# .rpm
cat > "$W/p.spec" <<C
Name: $N
Version: ${V%-*}
Release: ${V#*-}
Summary: $TEXT
License: MIT AND BSD-3-Clause AND Zlib AND bzip2-1.0.6
URL: https://github.com/OpaqWorks/$N
%description
$(sed 's/^ //' <<< "$ABOUT")
%install
install -Dm755 $S/OpaqsRustySamtools %{buildroot}/usr/bin/OpaqsRustySamtools
ln -s OpaqsRustySamtools %{buildroot}/usr/bin/opsam
for f in LICENSE LICENSE-samtools LICENSE-htslib THIRD-PARTY-LICENSES.txt README.txt; do install -Dm644 $S/\$f %{buildroot}/usr/share/doc/$N/\$f; done
%files
/usr/bin/OpaqsRustySamtools
/usr/bin/opsam
%dir /usr/share/doc/$N
%doc /usr/share/doc/$N/README.txt
%license /usr/share/doc/$N/LICENSE*
%license /usr/share/doc/$N/THIRD-PARTY-LICENSES.txt
C
rpmbuild -bb --quiet --target x86_64 -D "_topdir $W/rpm" -D "_buildhost localhost" -D "_binary_payload w9.gzdio" \
  -D "debug_package %{nil}" -D "__strip /bin/true" -D "_build_id_links none" -D "use_source_date_epoch_as_buildtime 1" "$W/p.spec"
cp "$W"/rpm/RPMS/x86_64/*.rpm "$OUT/"; cd "$OUT"; sha256sum ./*.deb ./*.rpm
