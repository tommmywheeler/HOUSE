# Floor Racers

A toy car race on the floor of a realistic 3D house. Six brick-built cars, one circuit through every room.

**Run it:** serve this folder with any web server, e.g. `python3 -m http.server`, then open http://localhost:8000. Opening `index.html` straight from disk won't work, because browsers block it from loading the model files.

- `index.html`: the game (three.js)
- `house.bin`: house, cars and track geometry
- `light.jpg`, `probe.png`: pre-calculated lighting
- `build/`: Python scripts that generate all of the above (Blender's `bpy`, numpy, scipy)
