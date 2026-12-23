#version 330

// (#4884) RAYLIBGAME_SKY_HALF: the half-resolution atmosphere dome (premultiplied by its alpha) upsampled over the stars.
in vec3 fragPosition;          // view direction (cube vertex, from skybox.vs)

uniform sampler2D texture0;    // the half-resolution dome
uniform vec4 viewRect;         // xy: the viewport's origin, zw: 1 / its size
uniform vec3 sunDir;           // towards the sun

out vec4 finalColor;

void main()
{
    // The sun disc's pixels are shaded at full resolution by atmosphere.fs (the same threshold there).
    if (dot(normalize(fragPosition), sunDir) >= 0.99984) discard;
    finalColor = texture(texture0, (gl_FragCoord.xy - viewRect.xy) * viewRect.zw);
}
