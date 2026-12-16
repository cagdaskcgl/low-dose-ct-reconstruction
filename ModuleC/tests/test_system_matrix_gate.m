function test_system_matrix_gate
% Requirement C3: compare with the exact sinogram from Module A.
rows=check_system_matrix([65 129 257]);
assert(rows.GlobalError(3)<0.05 && rows.WorstViewError(3)<0.08,'C3 failed');
assert(all(diff(rows.GlobalError)<0),'Error must fall on finer grids');
fprintf('C3 passed: %.2f%% overall, %.2f%% worst view at N = 257.\n', ...
    100*rows.GlobalError(3),100*rows.WorstViewError(3));
end
