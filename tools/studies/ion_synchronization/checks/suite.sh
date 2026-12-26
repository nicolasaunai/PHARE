one(){ r=$(TL=1500 chk5/t.sh draw 1 $1); echo "$r"; case "$r" in *"exit 0 "*) ;; *) TL=1500 chk5/t.sh none 1 $1;; esac; }; export -f one
xargs -P ${1:-1} -I{} bash -c 'one {}' < chk5/files.txt; echo done
