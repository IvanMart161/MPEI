function B = visible(K, cfg)
Rpr = cfg.Rz * cos(cfg.mask_angle_rad + (pi/2)) ...
    + sqrt((cfg.Rz * cos(cfg.mask_angle_rad + (pi/2)))^2 + cfg.Rh^2 + 2 * cfg.Rz * cfg.Rh);
R = norm(K - cfg.X_ecef_true);
if R > Rpr
    vis = 0;
else
    vis = 1;
end
B = vis;
end
