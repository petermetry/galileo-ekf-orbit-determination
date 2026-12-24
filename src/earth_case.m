function c = earth_case()
%EARTH_CASE  Constants, geometry and a priori values. Units: km, s, kg.
%
% Two-dimensional problem: the Earth is a non-rotating sphere at the origin
% and all orbits lie in the x-y plane.

c.GM    = 3.986004418e5;        % km^3/s^2
c.R     = 6378;                 % km
c.light = 299792.458;           % km/s

% Drag with an exponential atmosphere, density rho0 at the altitude z0
c.Cd   = 2.0;
c.area = 25e-6;                 % km^2
c.mass = 1000;                  % kg
c.z0   = 300;                   % km
c.H    = 14.7;                  % km

% State: x, y [km], vx, vy [km/s], rho0 [kg/km^3] at t = 0
c.x0     = [4.7230591e3; 4.7210591e3; -6.2288709; 6.2283709; 1.808e-2];
c.sigma0 = [0.01; 0.01; 1e-3; 1e-3; 0.1];

% Ground station: range 1 cm, range-rate 1 mm/s
c.station      = c.R * [cosd(225); sind(225)];
c.sigma_ground = [1e-5; 1e-6];

% Galileo E11 on a circular orbit. The angle is right ascension of the node
% plus true anomaly at sat.epoch.
c.sat.a     = 29599.8;          % km
c.sat.angle = 77.632 + 15.153;  % deg
c.sat.epoch = 0;                % s
c.sigma_gnss = [1e-4; 1e-5];    % pseudo-range 10 cm, pseudo-range-rate 1 cm/s

% In this data set the range-rate is divided by the pseudo-range, clock error
% included. With false the filter uses the geometric range, as in textbooks.
c.rate_over_pseudorange = true;

% Receiver clock: bias [s] at clock.t0 and drift [s/s]
c.clock.t0     = 16100;         % s
c.clock.x0     = [2e-6; 2.1e-8];
c.clock.sigma0 = [1; 1e-3];
end
