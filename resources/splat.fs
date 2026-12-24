#version 430

// Gaussian splat prototype (#3834 step 2): a soft round Gaussian, drawn additively. The renderer blends with
// glBlendFunc(GL_ONE, GL_ONE), so the colour is already premultiplied by the fragment's own alpha and the output
// alpha is 0: the HDR target's alpha channel must not accumulate.
in vec2 vUV;
in vec4 vColor;
out vec4 fragColor;

void main()
{
    float r2 = dot(vUV, vUV); // squared radius in units of the splat's own scale: 1.0 at the quad's edge
    if (r2 > 1.0) discard;
    float a = vColor.a * exp(-4.0 * r2); // exp(-4 r^2): ~0.018 at the edge, so the disc has no hard rim
    fragColor = vec4(vColor.rgb * a, 0.0);
}
