#!/bin/sh
# Przebudowa memo. -f markdown-smart WYLACZA inteligentna interpunkcje pandoca:
# bez tego "--" wracaloby jako en-dash, a proste cudzyslowy jako krzywe.
pandoc MVA_Society_memo.md -f markdown-smart -t html5 -s -c style.css \
  -o memo.html --metadata title="MVA allele catalogue - memo"
wkhtmltopdf -q --enable-local-file-access --page-size A4 \
  --margin-top 13mm --margin-bottom 13mm --margin-left 15mm --margin-right 15mm \
  memo.html MVA_Society_memo.pdf
