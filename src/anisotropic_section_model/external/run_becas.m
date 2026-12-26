function run_becas(becas_src, folder, outfile, loadsfile)
% RUN_BECAS  Run a local, licensed BECAS on the 2D input in FOLDER and write its stiffness
% matrix, mass matrix and centres to OUTFILE (text, read by
% anisotropic_section_model.external.becas.read_becas_results).
%
%   run_becas('/path/to/BECAS/src/matlab', 'case_folder', 'becas_out.txt')
%   run_becas('/path/to/BECAS/src/matlab', 'case_folder', 'becas_out.txt', 'loads.txt')
%
% With LOADSFILE (one section force vector per row, BECAS's order [Vx Vy N Mx My Mz]) it
% also writes, per load, BECAS's strains and stresses at the element centres in section
% axes and in material axes, and, if FOLDER holds a FAILMAT.in, BECAS's failure index at the
% element centres (read by ...external.becas.read_becas_stresses).
%
% This driver is ours; it only calls BECAS's documented functions (BECAS user guide,
% chapter "Using BECAS"). BECAS itself is never part of this repository.
addpath(genpath(becas_src));
options.foldername = folder;
utils = BECAS_Utils(options);
[Ks, csSol] = BECAS_Constitutive_Ks(utils);
Ms = BECAS_Constitutive_Ms(utils);
props = BECAS_CrossSectionProps(Ks, utils);
f = fopen(outfile, 'w');
fprintf(f, 'K=\n');
for i = 1:6
    fprintf(f, ' %.16e', Ks(i, :));
    fprintf(f, '\n');
end
fprintf(f, '\nM=\n');
for i = 1:6
    fprintf(f, ' %.16e', Ms(i, :));
    fprintf(f, '\n');
end
fprintf(f, '\nShearX=%.16e\nShearY=%.16e\n', props.ShearX, props.ShearY);
fprintf(f, 'ElasticX=%.16e\nElasticY=%.16e\n', props.ElasticX, props.ElasticY);
fprintf(f, 'elements=%d\nnodes=%d\n', utils.ne_2d, utils.nn_2d);
if nargin > 3 && ~isempty(loadsfile)
    loads = load(loadsfile);
    for k = 1:size(loads, 1)
        [strain, stress] = BECAS_CalcStrainsAndStresses(loads(k, :), csSol, utils);
        fprintf(f, '\nLOAD=%d\n', k);
        fprintf(f, ' %.16e', loads(k, :));
        fprintf(f, '\n');
        write_block(f, 'StressGlobalElement', stress.GlobalElement);
        write_block(f, 'StressMaterialElement', stress.MaterialElement);
        if isfield(utils, 'failMat') && ~isempty(utils.failMat)
            failure = BECAS_CheckFailure(utils, stress.MaterialElement, strain.MaterialElement);
            write_block(f, 'FailureElement', failure(:, 1));
        end
    end
end
fclose(f);
end

function write_block(f, name, A)
fprintf(f, '%s=%d %d\n', name, size(A, 1), size(A, 2));
for i = 1:size(A, 1)
    fprintf(f, ' %.16e', A(i, :));
    fprintf(f, '\n');
end
end
