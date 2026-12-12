function p = ov_px(w, h, l, b, r, t)
% Axes position from margins in CSS pixels (left, bottom, right, top)
p = [l/w b/h (w-l-r)/w (h-b-t)/h];
end
