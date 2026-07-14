#shader vertex
#version 330 core
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec4 aColor;
layout(location = 2) in vec3 aNormal;
layout(location = 3) in vec2 aTexCoord;

uniform mat4 uMVP;

out vec2 vTexCoord;
out vec4 vColor;

void main() {
    gl_Position = uMVP * vec4(aPosition, 1.0);
    vTexCoord   = aTexCoord;
    vColor      = aColor;
}

#shader fragment
#version 330 core
in  vec2 vTexCoord;
in  vec4 vColor;

uniform sampler2D uTexture;

out vec4 FragColor;

void main() {
    vec4 texel = texture(uTexture, vTexCoord);
    if (texel.a < 0.5) discard;
    FragColor = vColor * texel;
}
