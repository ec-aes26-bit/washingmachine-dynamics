%% literally george washingmachine
clear
clc

sim_time = 60;
dt = 0.02;
k = 10; %proportional coef 
c = 1;  %derivative coef

M = 30
m = .5
h = 1.2
r1 = 0.6
r2 = 0.7
x = 0;
y = -r1;
z = h/2;

Ixx = (1/12)*M*(3*(r1^2 + r2^2) + h^2) + m*(y^2 + z^2);
Ixy = -m*x*y;
Ixz = -m*x*z;
Iyx = -m*x*y;
Iyy = (1/12)*M*(3*(r1^2 + r2^2) + h^2) + m*(x^2 + z^2);
Iyz = -m*y*z;
Izx = -m*x*z;
Izy = -m*y*z;
Izz = (1/12)*M*(3*(r1^2 + r2^2) + h^2) + m*(y^2 + z^2);

Ib = [Ixx, Ixy, Ixz; Iyx, Iyy, Iyz; Izx, Izy, Izz]

% set initial rotation
nRb = eye(3);
%
Wx = 0.001;
Wy = 0.001;
target_speed = 2*pi; % set cylinder spin speed
Wz = target_speed;
%
Wx_dot = 0;
Wy_dot = 0;
Wz_dot = 0;
%
t_x = 0;
t_y = 0;
Tx_dot = 0;
Ty_dot = 0;

nWb = [Wx; Wy; Wz]
nTb = [0;0;0]

nHb = Ib * nWb
targ_nHb = [0; 0; Izz*Wz];
step_count = 0;
RM_N = 0;
RM_B = 0;

particle_attached = true;
particle_p_vector_N = [0; -r1; h/2];
particle_p_vector_B = [0; -r1; h/2];
particle_v_vector_N = cross(particle_p_vector_B .* [1; 1; 0], nWb);
particle_v_vector_B = cross(particle_p_vector_B .* [1; 1; 0], nWb);

nPq_bstuck = particle_p_vector_B;
c_moment = 0;

step_array_1 = zeros(3, sim_time/dt);
step_array_2 = zeros(3, sim_time/dt);
line = animatedline('MaximumNumPoints',100);
figure(1)

while (step_count < sim_time/dt)
    % Calc moments
    Mx = Ixx*Wx_dot + Ixy*(Wy_dot - Wx*Wz) + Ixz*(Wz_dot + Wx*Wy) + (Izz - Iyy)*Wy*Wz + Iyz*(Wy^2 - Wz^2);
    %
    My = (Ixx - Izz)*Wz*Wx + Iyy*Wy_dot + Ixy*(Wx_dot + Wy*Wz) + Iyz*(Wz_dot - Wx*Wy) + Ixz*(Wz^2 - Wx^2);
    %
    Mz = (Iyy - Ixx)*Wx*Wy + Izz*Wz_dot + Ixy*(Wx^2 - Wy^2) + Ixz*(Wx_dot - Wy*Wz) + Iyz*(Wy_dot + Wx*Wz);

    %Mb = [Mx; My; Mz];
    nWb_dot = inv(Ib)*([0;0;0] + RM_B + c_moment - cross(nWb, nHb));
    nWb = nWb + nWb_dot * dt;
    nHb = Ib * nWb;
    nWb_t = inv(Ib) * nHb;
    %
    Wx = nWb_t(1, 1);
    Wy = nWb_t(2, 1);
    Wz = nWb_t(3, 1);
    %
    nWb = nWb_t;
    %
    Wx_dot = nWb_dot(1, 1);
    Wy_dot = nWb_dot(2, 1);
    Wz_dot = nWb_dot(3, 1);
    %rotate b frame
    nWb_B = nWb;
    nWb_N = transpose(nRb)* nWb_B;
    WxB = [0, -Wz, Wy; Wz, 0, -Wx; -Wy, Wx, 0];
    nRb = nRb * expm(WxB * dt);
    %
    nPq = transpose(nRb) * [x;y;z];
    
    nTb = nTb + nWb * dt;
    RM_B = [1,0,0;0,1,0;0,0,0]*(-k * nTb - c * nWb); % reaction moment onto
    % frame to hold cylinder

    % grav check
    a_centripetal = (nWb(3, 1)*r1)^2 / r1;
    % m*a_centripetal*h/2
    z_radius_vector = [x;y;0];
    a_centripetal_vector = transpose(nRb) * (a_centripetal * z_radius_vector);
    particle_a_vector_N = a_centripetal_vector;
    % collision check by only using free body particle step
    %particle_v_vector_N = particle_v_vector_N + particle_a_vector_N*dt;
    %particle_p_vector_N = particle_p_vector_N + particle_v_vector_N*dt;
    nAq_bfree = [0; -9.8; 0];
    nVq_bfree = particle_v_vector_N + nAq_bfree * dt;
    nPq_bfree = particle_p_vector_N + nVq_bfree * dt;
    nPq_bfree_B = nRb * nPq_bfree; % calc projectile motion position
    %
    rq_bfree = sqrt(nPq_bfree_B(1,1)^2 + nPq_bfree_B(2,1)^2);
    if (rq_bfree > r1)
        % particle stuck to cylinder
        if (particle_attached == false)
            fprintf("crash \n");
            particle_attached = true;
            % recalc new attach position inside the machine cylinder
            nPq_bstuck = nPq_bfree_B .* [r1/rq_bfree;r1/rq_bfree;1];
            %nPq_bstuck(3,1)
            % calc crash angular moment onto cylinder
            c_moment = cross(nPq_bstuck, m.*nVq_bfree);
        else
            c_moment = 0;
        end
        particle_p_vector_N = transpose(nRb) * nPq_bstuck;
        particle_p_vector_B = nPq_bstuck;
        particle_v_vector_B = cross(particle_p_vector_B .* [1; 1; 0], nWb);
        particle_v_vector_N = transpose(nRb) * particle_v_vector_B;
    else
        % particle in free projectile motion
        particle_p_vector_N = nPq_bfree;
        particle_v_vector_N = nVq_bfree;
        particle_attached = false;
    end
    %
    step_count = step_count + 1;
    step_array_1(:,step_count) = particle_p_vector_N;
    step_array_2(:,step_count) = transpose(nRb) * RM_B;

    %line
    axis equal
    axis([-r2, r2, -h/2 - 0.5, h/2 + 0.5, -r2, r2])
    title("Particle Path in Washing Machine");
    xlabel("x, m");
    ylabel("z, m");
    zlabel("y, m");
    %addpoints(line, particle_p_vector_N(1,1), particle_p_vector_N(3,1), particle_p_vector_N(2,1))
    %drawnow

end
figure(2)
plot3(step_array_1(1, :), step_array_1(3, :), step_array_1(2, :))
axis equal
xlabel("x, m");
ylabel("z, m");
ylim([-h/2 - 0.5, h/2 + 0.5])
zlabel("y, m");
title("Particle Path in Washing Machine");
figure(3)
plot3(step_array_2(1, :), step_array_2(3, :), step_array_2(2, :))
axis equal
xlabel("x, N*m");
ylabel("z, N*m");
zlabel("y, N*m");
title("Reaction Moment from Machine Frame");

