# Third-party notices

Code in this repository that was ported or adapted from other projects, with the notice each licence asks for. Libraries
that are built or fetched as a whole (raylib, GLFW, Dear ImGui, GoogleTest and the like) carry their own licence files and
are not listed here.

## miplands

- What: the water surface's corner rule (how the columns round a grid corner share its height: `aroundCorner`, `edgeOf`,
  `riseOf`), ported to GLSL in `resources/water_surface.vs` and to C++ in `src/engine/waterhf.cpp` (#3451, design #3449).
- From: https://github.com/reczkok/miplands at `c99b854`, `src/water/fluid/draw.ts` and `src/water/edges.ts`.

```
MIT License

Copyright (c) 2026 Konrad Reczko

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
