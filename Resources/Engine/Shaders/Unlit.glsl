#shader vertex
#version 450 core
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec4 aColor;
layout(location = 2) in vec3 aNormal;
layout(location = 3) in vec2 aTexCoord;

layout(std140, binding = 0) uniform EngineUBO
{
    mat4 ubo_Model;
    mat4 ubo_View;
    mat4 ubo_Projection;
    vec3 ubo_ViewPos;
    float ubo_Time;
};

out vec2 vTexCoord;

void main() {
    vTexCoord = aTexCoord;
    gl_Position = ubo_Projection * ubo_View * ubo_Model * vec4(aPosition, 1.0);
}

#shader fragment
#version 450 core
in vec2 vTexCoord;

uniform sampler2D uDiffuse;
uniform vec3 uDiffuseColor;
uniform float uAlphaClippingThreshold = 0.0;

out vec4 FragColor;

void main() {
    vec4 color = texture(uDiffuse, vTexCoord) * vec4(uDiffuseColor, 1.0);

    if (color.a < uAlphaClippingThreshold) {
        discard;
    }

    FragColor = color;
}
