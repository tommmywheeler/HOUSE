sed "s/SIZE_TOTAL/$(cat site/*.jpg site/*.png site/house.bin | wc -c)/" index.src.html > site/index.html
