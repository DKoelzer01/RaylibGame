#version 330

// Art models in the shadow cascades (#2454): depth only; alpha-masked materials (leaves, fences) cut their holes.
in vec2 fragUV;

uniform vec4 baseColor;      // the material's factor (its alpha)
uniform vec4 maps;           // x: a base colour texture is bound
uniform float alphaCutoff;   // < 0: opaque
uniform sampler2D texBase;

out vec4 finalColor;

void main()
{
    if (alphaCutoff >= 0.0) {
        float a = baseColor.a * (maps.x > 0.5 ? texture(texBase, fragUV).a : 1.0);
        if (a < alphaCutoff) discard;
    }
    finalColor = vec4(1.0);
}
