# Floor Racers

A toy car race on the floor of a realistic 3D house. Six brick-built cars, one circuit through every room.

**Run it:** serve this folder with any web server, e.g. `python3 -m http.server`, then open http://localhost:8000. Opening `index.html` straight from disk won't work, because browsers block it from loading the model files.

- `index.html`, `main.js`: the game (three.js)
- `house.json`: house, cars and track geometry
- `light.jpg`, `probe.png`: pre-calculated lighting
- `build/`: Python scripts that generate all of the above (Blender's `bpy`, numpy, scipy)

**Controls:** arrows or WASD to drive, Space to jump (hold it through a bend to drift, let go for a boost), E to use an item, R to get back on track, Q to look behind, M for sound, Esc or P for the menu, F for fullscreen. On a phone the car speeds up by itself: slide your left thumb to steer, pull it down to brake, and use the Jump, Brake and item buttons. With an Xbox controller: right trigger to go, left trigger to brake, left stick to steer, A to jump and drift, X for items, right stick to look around, LB to look behind, Y to get back on track, Menu to pause. Steering sharpness is in the pause menu.
