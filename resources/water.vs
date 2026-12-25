#version 330

in vec3 vertexPosition;
in vec3 vertexNormal;
in vec2 vertexTexCoord;     // x: depth to the floor (m), y: fluid kind (fluids.txt; 0 water)
in vec4 vertexColor;        // the current (#361): rgb = body-local direction * 0.5 + 0.5, a = speed / 4 m/s

uniform mat4 mvp;
uniform mat4 matModel;
uniform vec3 chunkTexOrigin; // chunk origin wrapped to the texture repeat (as in lighting.vs)

// (#5854, s0far.h) The generated river round the S0 window, lifted to meet it. s0Lift 0 (the default): off.
uniform int s0Lift;
uniform vec3 s0LiftCentre;                             // render space: the body's centre
uniform vec3 s0LiftUp, s0LiftEast, s0LiftNorth;        // the region's tangent frame, render space
uniform vec4 s0LiftFrame;                              // x: planet radius (m), y: floor radius, zw: texel (0, 0), m east and north
uniform sampler2D s0LiftTex;                           // a texel a column: lift, generated level over the floor, 1 on a river

// How far up (render space) a vertex of the river at p goes; only near the generated level: not a cave's water under it.
vec3 s0Lifted(vec3 p) {
    vec3 d = p - s0LiftCentre;
    float along = dot(d, s0LiftUp);
    if (along <= 0.0) return vec3(0.0);
    vec2 c = vec2(dot(d, s0LiftEast), dot(d, s0LiftNorth)) / along * s0LiftFrame.x - s0LiftFrame.zw - 0.5;
    ivec2 size = textureSize(s0LiftTex, 0);
    if (any(lessThan(c, vec2(0.0))) || any(greaterThanEqual(c, vec2(size) - 1.0))) return vec3(0.0);
    ivec2 i = ivec2(c);
    vec2 f = c - vec2(i);
    float lift = 0.0, level = 0.0, weight = 0.0;
    for (int k = 0; k < 4; ++k) {
        ivec2 o = ivec2(k & 1, k >> 1);
        vec3 t = texelFetch(s0LiftTex, i + o, 0).rgb;
        float w = (o.x == 1 ? f.x : 1.0 - f.x) * (o.y == 1 ? f.y : 1.0 - f.y) * t.b;
        lift += w * t.r;
        level += w * t.g;
        weight += w;
    }
    if (weight <= 0.0 || abs(length(d) - s0LiftFrame.y - level / weight) > 1.5) return vec3(0.0);
    return normalize(d) * (lift / weight);
}

out vec3 fragPosition;  // world (render) space
out vec3 fragNormal;    // world space
out vec3 fragTexPos;    // body-aligned, wrapped (ripples stay put and seamless)
out vec3 fragChunkPos;  // chunk-local (overlap clipping)
out float fragDepth;     // depth to the sea floor (m)
flat out int fragKind;   // fluid kind
out vec4 fragFlow;       // the current: xyz direction (body-aligned, as fragTexPos), w speed (m/s)
out vec3 fragFlowW;      // the current's direction in world (render) space, as fragNormal: for tilting the normal
out float fragGen;       // (#1164) 1: undisturbed generated water (sea, lake): its shores foam
out float fragShut;      // (#4881) 1: under ground or a roof: no sun in Minimal
out float fragHF;        // (#3453) 1: the top surface of a column the height surface draws (water.fs hfMode holds it back)

void main()
{
    vec3 position = vertexPosition;
    if (s0Lift != 0 && int(vertexTexCoord.y) % 16 == 0) position += inverse(mat3(matModel)) * s0Lifted(vec3(matModel * vec4(position, 1.0)));
    fragPosition = vec3(matModel * vec4(position, 1.0));
    fragNormal = normalize(mat3(matModel) * vertexNormal);
    fragTexPos = vertexPosition + chunkTexOrigin;
    fragChunkPos = vertexPosition;
    fragDepth = vertexTexCoord.x;
    fragShut = vertexTexCoord.y > 15.5 ? 1.0 : 0.0;
    fragKind = int(vertexTexCoord.y - 16.0 * fragShut + 0.5);
    // The mesher adds 0.25 for generated water and 0.125 for a handed-over top surface (in eighths: bit 1 and bit 0).
    int eighths = int(fract(vertexTexCoord.y) * 8.0 + 0.5);
    fragGen = (eighths & 2) != 0 ? 1.0 : 0.0;
    fragHF = (eighths & 1) != 0 ? 1.0 : 0.0;
    fragFlow = vec4(vertexColor.rgb * 2.0 - 1.0, vertexColor.a * 4.0);
    fragFlowW = mat3(matModel) * fragFlow.xyz;
    gl_Position = mvp * vec4(position, 1.0);
}
