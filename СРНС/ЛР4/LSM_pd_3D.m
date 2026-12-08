function [X, DOP] = LSM_pd_3D(X_0, y, SatPos)
N = length(y);
k = 0;
X = X_0;
X_stor = X_0;
while 1
    H = zeros(N, 4);
    Y = zeros(N, 1);
    for j = 1:N
        D = sqrt((SatPos(1,j) - X(1,1))^2 + (SatPos(2,j) - X(2,1))^2 + (SatPos(3,j) - X(3,1))^2);
        H(j,1) = (X(1,1) - SatPos(1,j)) / D;
        H(j,2) = (X(2,1) - SatPos(2,j)) / D;
        H(j,3) = (X(3,1) - SatPos(3,j)) / D;
        H(j,4) = 1;
        Y(j,1) = D + X(4,1);
    end
    X_prev = X;
    X = X + inv(H' * H) * H' * (y - Y);
    k = k + 1;
    norm_nev = norm(y - Y);
    X_stor = [X_stor X];
    if (norm(X - X_prev) < 0.001) || (k > 10)
        break
    end
end
DOP = sqrt(trace(inv(H' * H)));
end
