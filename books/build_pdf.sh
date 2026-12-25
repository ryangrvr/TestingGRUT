#!/bin/sh
# Builds the readable copy of the working theory: sh books/build_pdf.sh [output.pdf]
# Needs pandoc, Node with Playwright and Chromium, and the Latin Modern fonts (Debian: fonts-lmodern).
set -e
cd "$(dirname "$0")"; out=${1:-GRUT_WORKING_THEORY.pdf}; tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
{ echo '<style>'; cat print.css; echo '</style>'; } > "$tmp/style.html"
# pictures come from this repository, at the version the text names
raw=https://raw.githubusercontent.com/ryangrvr/TestingGRUT
grep -oE "$raw/[0-9a-f]{40}/[^)]*" GRUT_WORKING_THEORY.md | sort -u | while read -r u; do r=${u#"$raw"/}; mkdir -p "$tmp/$(dirname "$r")"; git show "${r%%/*}:${r#*/}" > "$tmp/$r"; done
sed "s#$raw/#$tmp/#g" GRUT_WORKING_THEORY.md > "$tmp/book.md"
pandoc -s --toc --mathml --section-divs -f markdown -H "$tmp/style.html" "$tmp/book.md" -o "$tmp/book.html"
node -e '
const {chromium}=require("playwright");(async()=>{const [page_,out]=process.argv.slice(1);const b=await chromium.launch();const p=await b.newPage();
await p.goto("file://"+page_);await p.evaluate(()=>document.fonts.ready);const lost=await p.evaluate(()=>[...document.images].filter(i=>!i.naturalWidth).map(i=>i.src));if(lost.length)throw Error("missing pictures: "+lost);await p.pdf({path:out,preferCSSPageSize:true,printBackground:true,outline:true,tagged:true});await b.close()})().catch(e=>{console.error(e);process.exit(1)})' "$tmp/book.html" "$out"
