function fn = cal_fn(f, n)

% eq3.21b
% FFT of Y Direction
ny = size(f, 2);
fn = 0;

for yy = 1:ny
    fn = fn + f(:, yy) * exp(-2*pi*1i/ny*n*(yy-1));
end

fn = fn / ny;


% W = exp(-2*pi*1i/ny*n);
% 
% f * W.^(0:ny-1)' ; 

end
