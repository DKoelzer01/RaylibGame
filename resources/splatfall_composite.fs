#version 430

// (#6033) The splat falls' one water body: shaded from the thickness and the mean normal, blended premultiplied over the
// scene, writing display-encoded colour as the other world shaders do.
in vec2 vUV;
out vec4 fragColor;

uniform sampler2D uThick;  // thickness, t * white, t * depth
uniform sampler2D uNormal; // t * normal
uniform vec3 uSun;         // view space, towards it
uniform vec3 uUp;          // view space
uniform vec3 uAmbient;
uniform vec2 uTan;         // tan of the half field of view, x and y
uniform float uAbsorb;     // 1/m

void main() {
    // a small blur joins the points into one body instead of grain
    vec2 px = 1.0 / vec2(textureSize(uThick, 0));
    vec4 a = texture(uThick, vUV) * 0.4;
    vec3 sum = texture(uNormal, vUV).xyz * 0.4;
    for (int k = 0; k < 4; ++k) {
        vec2 at = vUV + px * 1.5 * vec2((k & 1) * 2 - 1, (k & 2) - 1);
        a += texture(uThick, at) * 0.15;
        sum += texture(uNormal, at).xyz * 0.15;
    }
    float t = a.r;
    if (t < 1e-4) discard;
    float alpha = 1.0 - exp(-uAbsorb * t);
    vec3 n = sum / t * 0.4;
    // the slope of the thickness tilts the normal at a body's edges
    vec2 slope = vec2(texture(uThick, vUV + vec2(px.x, 0)).r - texture(uThick, vUV - vec2(px.x, 0)).r,
                      texture(uThick, vUV + vec2(0, px.y)).r - texture(uThick, vUV - vec2(0, px.y)).r);
    n = normalize(n - vec3(slope / (t + 0.01), 0.0) * 0.5 + vec3(0.0, 0.0, 0.2));
    vec3 toEye = -normalize(vec3((vUV * 2.0 - 1.0) * uTan, -1.0));
    float fresnel = 0.02 + 0.98 * pow(1.0 - clamp(dot(n, toEye), 0.0, 1.0), 5.0);
    vec3 refl = reflect(-toEye, n);
    float upness = dot(refl, uUp);
    vec3 sky = mix(vec3(0.12, 0.14, 0.12), vec3(0.45, 0.62, 0.85), smoothstep(-0.2, 0.5, upness));
    float day = clamp(dot(uAmbient, vec3(0.33)) * 3.0, 0.05, 1.0);
    float lit = max(dot(n, uSun), 0.0) + 0.3 * max(dot(-n, uSun), 0.0);
    vec3 body = vec3(0.07, 0.17, 0.21) * (uAmbient + vec3(0.6 * lit));
    vec3 col = mix(body, sky * day, clamp(fresnel + 0.12, 0.0, 1.0));
    float white = clamp(a.g / t, 0.0, 1.0);
    col = mix(col, vec3(0.82, 0.87, 0.9) * (uAmbient + vec3(0.45 + 0.4 * lit) * day), white * 0.85);
    col += vec3(1.0, 0.96, 0.88) * pow(max(dot(refl, uSun), 0.0), 120.0) * 1.5 * day;
    col = pow(max(col, vec3(0.0)), vec3(1.0 / 2.2));
    fragColor = vec4(col * alpha, alpha);
}
