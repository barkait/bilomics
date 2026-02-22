clear all;close all hidden;clc
%% load data
load('bilomics.mat')

%% plot a set of genes over control, pdac pre and post
GENE_THRESH=3000;

%ind_high=find(sum(t.seq_data)>UMI_THRESH);
ind_high=find(sum(t.seq_data>0)>GENE_THRESH);
ind_control=find(strcmpi(t.cancer,'control'));
ind_control=intersect(ind_control,ind_high);
ind_control=intersect(ind_control,find(strcmpi(t.drain,'NGT')));

ind_pdac=find(strcmpi(t.cancer,'PDAC'));
ind_pdac=intersect(ind_pdac,ind_high);
ind_pdac=intersect(ind_pdac,find(strcmpi(t.drain,'NGT')));
ind_pdac_pre=intersect(ind_pdac,find(t.time<0));

indices = [ind_control(:);ind_pdac_pre];
fprintf("Median sum of UMIs: %f\n", median(sum(t.seq_data(:,indices))));
fprintf("Males: %d(%.2f%%)\n", sum(strcmpi(t.sex(indices),'male')),100*mean(strcmpi(t.sex(indices),'male')));
fprintf("Females: %d(%.2f%%)\n", sum(strcmpi(t.sex(indices),'female')),100*mean(strcmpi(t.sex(indices),'female')));
fprintf("Age: %.1f\n", mean(t.age(indices)));
fprintf("%% resectable: %f\n",1-sum([...
    sum(strcmpi(t.surgeryType(ind_pdac),'nan')),sum(contains(t.surgeryType(ind_pdac),'Aborted')),...
    sum(contains(t.surgeryType(ind_pdac),'Hepaticojej'))])/length(ind_pdac))

% export to xlsx
counts_tbl = cell([length(t.gene_name)+1, length(indices)+1]);
counts_tbl(2:end,1) = t.gene_name;
counts_tbl(1,2:end) = t.sample_name(indices);
counts_tbl(2:end,2:end) = num2cell(t.seq_data(:,indices));
counts_tbl{1,1} = 'gene_name';
counts_tbl_exp = cell2table(counts_tbl(2:end,:), 'VariableNames', counts_tbl(1,:));
writetable(counts_tbl_exp, 'Supp_tables.xlsx','Sheet','UMI_table');
counts_tbl(2:end,2:end) = num2cell(t.mat_norm(:,indices));
counts_tbl_exp = cell2table(counts_tbl(2:end,:), 'VariableNames', counts_tbl(1,:));
writetable(counts_tbl_exp, 'Supp_tables.xlsx','Sheet','mat_norm');
writetable(counts_tbl_exp, "mat_norm.csv");

% create metadata table
fields_to_keep = ["sample_name","age","sex","cancer","diagnosis","bmi","surgery_type","meds","pmh","psh"];
T = struct2table(rmfield(t, setdiff(fieldnames(t), fields_to_keep)));
T = T(indices,:);
writetable(T, "Supp_tables.xlsx","Sheet","Patients_metadata");

indicator = [repmat(1,length(ind_control),1); repmat(2,length(ind_pdac_pre),1)];

%% load cellanneal
%ca_rslt_path= "cellanneal_pdac_control_mat_norm_Tue_Mar__4_19-02-30_2025/deconvolution_results/deconvolution_pdac_control_mat_norm.csv";
%addpath('X:\Common\Lab_matlab_functions\Violinplot-Matlab-master')
ca_rslt_path = "deconvolution_mat_norm.csv";
ca_rslt = readtable(ca_rslt_path);

ca.sample_name = ca_rslt.Var1;
ca.cell_type = ca_rslt.Properties.VariableNames(2:(end-2));
ca.mat = table2array(ca_rslt(:,2:end));
ca.class = cell(size(ca.sample_name));

SPEARMAN_THRESH = 0.3;

ind_ca = find(ca_rslt.rho_Spearman >= SPEARMAN_THRESH);

[c,ia,ib] = intersect(ca.sample_name(ind_ca), t.sample_name);
ca.class(ind_ca) = t.cancer(ib);
ca_pdac = find(strcmpi(ca.class(ind_ca), "PDAC"));
ca_control = find(strcmpi(ca.class(ind_ca),"Control"));

p_val = nan(size(ca.cell_type));
for ii = 1:length(ca.cell_type)
    p_val(ii) = ranksum(ca.mat(ind_ca(ca_pdac),ii), ca.mat(ind_ca(ca_control),ii));
end
q_val = mafdr(p_val);

SHOW_ONLY_PIT_CELLS = 1;
figure;
for ii = 1:length(ca.cell_type)
    if ~strcmpi(ca.cell_type{ii}, "Mature_pit_cells")
        continue
    end
    nexttile
    violinplot(ca.mat(ind_ca,ii),ca.class(ind_ca));
    
    plot([1,2],[median(ca.mat(ind_ca(find(strcmpi(ca.class(ind_ca),'Control'))),ii)), ...
        median(ca.mat(ind_ca(find(strcmpi(ca.class(ind_ca),'PDAC'))),ii))],'k');
    title(sprintf("%s\nq-value=%.2f",strrep(ca.cell_type{ii},'_',' '),q_val(ii)));
    ylabel("Estimated fraction of sample");
    box on;grid on;axis square;
end
exportgraphics(gcf, 'pit_cells.pdf', 'ContentType', 'vector');


%% add clustergram
EXP_THRESH=1e-3;

ind_genes=find(median(t.mat_norm(:,indices),2)>EXP_THRESH);
mat=t.mat_norm(ind_genes,indices);
mat=mat./sum(mat);
Z=(mat-mean(mat,2))./std(mat,[],2);

% define color structure
y = repmat({'b'},length(t.sample_name),1);
y(ind_pdac_pre)={'r'};
clr_struct = struct('Labels',t.sample_name,'Colors',y);

rng(1);
cgo=clustergram(Z,'Rowlabels',t.gene_name(ind_genes),'columnlabels',...
    t.sample_name(indices),...
    'ColumnPDist','spearman','RowPDist','spearman','Colormap',...
    redbluecmap,'ColumnLabelsColor',clr_struct(indices),'LabelsWithMarkers',true);

ctrl_cluster_size = 25;
pdac_cluster_size = 29;
ctrl_in_ctrl = 20;
pdac_in_pdac = 19;

p_pdac = 1-hygecdf(pdac_in_pdac,length(indices),length(ind_pdac),pdac_cluster_size);
fprintf("Enrichment test for PDAC cluster %.3e\n",p_pdac);
p_ctrl = 1-hygecdf(ctrl_in_ctrl, length(indices), length(ind_control), ctrl_cluster_size);
fprintf("Enrichment test for Control cluster %.3e\n",p_ctrl);

%% test a classifier
N_ITER = 1000;
SHOW_AUCS = 1;
if N_ITER > 100
    SHOW_AUCS = 0;
end

rng(1);
AUC_ALL=[];
Xall=[];
Yall=[];

cancer_genes = cell([N_ITER, 1]);
control_genes = cell([N_ITER, 1]);

if SHOW_AUCS
    figure;
end
for i=1:N_ITER
    if mod(i,100) == 0
        fprintf("%d/%d\n",i,N_ITER);
    end
    TEST_SET_SZ=0.4;
    PN = 1e-6;
    RATIO_THRESH=1.5;
    EXP_THRESH=1e-4;

    ind_genes=find(median(t.mat_norm(:,indices),2)>EXP_THRESH);
    mat=t.mat_norm(ind_genes,indices);
    mat=mat./sum(mat);

    cv = cvpartition(size(indices,1),'HoldOut', TEST_SET_SZ);
    idx = cv.test;

    ind_train =find(~idx);
    ind_test = find(idx);

    ind_controlt = ind_train(find(indicator(ind_train)==1));
    ind_pdact = ind_train(find(indicator(ind_train)==2));

    m_control=mean(mat(:,ind_controlt),2);
    m_pdac=mean(mat(:,ind_pdact),2);

    mx=max([m_control m_pdac],[],2);
    ratio=(PN+m_pdac)./(PN+m_control);

    ind_low=find(ratio<1/RATIO_THRESH & mx>EXP_THRESH);
    ind_high=find(ratio>RATIO_THRESH & mx>EXP_THRESH);
    control_genes{i} = t.gene_name(ind_genes(ind_low));
    cancer_genes{i} = t.gene_name(ind_genes(ind_high));
    if SHOW_AUCS
        display('control genes:');
        t.gene_name(ind_genes(ind_low))
        display('cancer genes:');
        t.gene_name(ind_genes(ind_high))
    end

    eta=sum(mat(ind_high,:))./(sum(mat(ind_high,:)+sum(mat(ind_low,:))));

    p=kruskalwallis(eta(ind_test),indicator(ind_test),'off');
    if SHOW_AUCS
        nexttile
        violinplot(eta(ind_test),indicator(ind_test));
        set(gca,'xticklabel',{'control','pdac','pdac post'});
        title(['Cancer score by genes from training set shown on test set, p=' num2str(p,'%.2e')]);
    end

    vec=eta(ind_test);
    labels=indicator(ind_test)==2;
    [X,Y,T,AUC] = perfcurve(labels,vec,1);
    Xall=[Xall X];
    Yall=[Yall Y];

    if SHOW_AUCS
        nexttile;
        plot(X,Y,'linewidth',2);hold on;
        line(xlim,xlim);
        plot([0 1], [0 1], '--k');
        xlabel('False positives');
        ylabel('True positives');
        title(['AUC=' num2str(AUC)]);
    end

    AUC_ALL=[AUC_ALL AUC];
end

if SHOW_AUCS
    sgtitle(['Mean AUC=' num2str(mean(AUC_ALL)) ', MEDIAN AUC=' num2str(median(AUC_ALL))])
end

% summarize with grid
clr='k';
Xall_vec=Xall(:);
Yall_vec=Yall(:);
xgrid=0:0.1:1;
mnY=[];
for i=1:length(xgrid)-1
    ind=find(Xall_vec>=xgrid(i) & Xall_vec<=xgrid(i+1));
    mnY=[mnY median(Yall_vec(ind))];
end
mnY=[0 mnY];
mnY=[mnY 1];
xgrid=[xgrid 1];

figure;
hold on
plot(xgrid(1:end),smooth(mnY,5),clr, 'LineWidth',2);
grid on;
axis tight;
box on;
xlabel('False Positive Rate');
ylabel('True Positive Rate');
mAUC=mean(AUC_ALL);
axis([0 1 0 1])
hold on;
plot([0 1],[0 1],'r--');
title(sprintf("PDAC classifier, Mean AUC=%.2f",mAUC))
axis square
exportgraphics(gcf, 'AUC.pdf', 'ContentType', 'vector');

%% export genes list
cancer_genes_sum = zeros(size(t.gene_name));
control_genes_sum = zeros(size(t.gene_name));
for ii = 1:length(cancer_genes)
    [~,ia,~] = intersect(t.gene_name, cancer_genes{ii});
    cancer_genes_sum(ia) = cancer_genes_sum(ia) + 1;

    [~,ia,~] = intersect(t.gene_name, control_genes{ii});
    control_genes_sum(ia) = control_genes_sum(ia) + 1;
end

TOP_N = 20;
FRAC_THRESH = 0.5;

ind_control=find(strcmpi(t.cancer,'control'));
ind_control=intersect(ind_control,ind_high);
ind_control=intersect(ind_control,find(strcmpi(t.drain,'NGT')));

ind_pdac=find(strcmpi(t.cancer,'PDAC'));
ind_pdac=intersect(ind_pdac,ind_high);
ind_pdac=intersect(ind_pdac,find(strcmpi(t.drain,'NGT')));
ind_pdac_pre=intersect(ind_pdac,find(t.time<0));

m_controls = mean(t.mat_norm(:,ind_control),2);
m_pdac = mean(t.mat_norm(:,ind_pdac_pre),2);
PN=1e-6;
ratio = (m_pdac+PN)./(m_controls+PN);
log2fc = log2(ratio);

%[~,ord_orig] = sort(cancer_genes_sum,'descend');
group_col = repmat("PDAC", height(t.gene_name), 1);
tmp_tbl_pdac = table(t.gene_name,cancer_genes_sum/N_ITER, m_pdac,m_controls,ratio,log2fc, group_col,...
    'VariableNames',{'gene_name','fraction','mean_PDAC','mean_controls','ratio','log2fc_PDAC_vs_controls','group'});
tmp_tbl_pdac = tmp_tbl_pdac(tmp_tbl_pdac.fraction > FRAC_THRESH,:);
tmp_tbl_pdac = sortrows(tmp_tbl_pdac,'fraction','descend');
writetable(tmp_tbl_pdac, 'all_cancer_genes.csv');
writetable(tmp_tbl_pdac, 'Supp_tables.xlsx','Sheet','Cancer_genes');
writetable(tmp_tbl_pdac(1:TOP_N,:),'top_cancer_genes.csv');
fprintf("Number of PDAC genes: %d\n",size(tmp_tbl_pdac,1))

%[~,ord_orig] = sort(control_genes_sum,'descend');
group_col = repmat("control", height(t.gene_name), 1);
tmp_tbl_control = table(t.gene_name,control_genes_sum/N_ITER, m_pdac,m_controls,ratio,log2fc,group_col,...
    'VariableNames',{'gene_name','fraction','mean_PDAC','mean_controls','ratio','log2fc_PDAC_vs_controls','group'});
tmp_tbl_control.group = repmat('control', height(tmp_tbl_control), 1);
tmp_tbl_control = tmp_tbl_control(tmp_tbl_control.fraction > FRAC_THRESH,:);
tmp_tbl_control = sortrows(tmp_tbl_control,'fraction','descend');
writetable(tmp_tbl_control, 'all_control_genes.csv');
writetable(tmp_tbl_control, 'Supp_tables.xlsx','Sheet','Control_genes');
writetable(tmp_tbl_control(1:TOP_N,:),'top_control_genes.csv');
fprintf("Number of Control genes: %d\n",size(tmp_tbl_control,1))

% create MA plot
joint_tbl = [tmp_tbl_control; tmp_tbl_pdac];
joint_tbl.max = max([joint_tbl.mean_PDAC, joint_tbl.mean_controls],[],2);
joint_tbl.log10_max = log10(joint_tbl.max+PN);
joint_tbl.score = abs(joint_tbl.log2fc_PDAC_vs_controls) .* joint_tbl.max;
joint_tbl = sortrows(joint_tbl,'score','descend');

SZ= 25;
figure; 
scatter(joint_tbl.log10_max, joint_tbl.log2fc_PDAC_vs_controls,SZ,'filled','MarkerFaceColor','#b5b5b5');hold on

genes_to_show = 20;
for ii = 1:genes_to_show
    if strcmpi(joint_tbl.group{ii},"PDAC")
        my_color="r";
    else
        my_color="b";
    end
    scatter(joint_tbl.log10_max(ii), joint_tbl.log2fc_PDAC_vs_controls(ii),SZ,'filled','MarkerFaceColor',my_color);
    text(joint_tbl.log10_max(ii), joint_tbl.log2fc_PDAC_vs_controls(ii), joint_tbl.gene_name{ii},'Color',my_color,"FontWeight","bold");
end


fprintf("Median ratio PDAC:%f\n",median(tmp_tbl_pdac.ratio))
fprintf("Median ratio controls:%f\n",median(tmp_tbl_control.ratio))
fprintf("Median log2fc PDAC:%f\n",median(tmp_tbl_pdac.log2fc_PDAC_vs_controls))
fprintf("Median log2fc controls:%f\n",median(tmp_tbl_control.log2fc_PDAC_vs_controls))

yline(0);
yline(-1, 'b--');
yline(1, 'r--');box on; axis square
xlabel("Log10(Max expression PDAC, controls)");
ylabel("Log2FC(PDAC/Controls)");box on;
exportgraphics(gcf, 'MA_pdac_controls.pdf', 'ContentType', 'vector');

%min_log2fc = 1;
%length(find(abs(joint_tbl.log2fc_PDAC_vs_controls) > min_log2fc))



%% Load metadata from Oran and seek markers of outcome or other clinical parameters
%M=readtable('X:\Common\Lab_Papers\Bilomics_PDAC\20260114_metadata.xlsx');
%M=readtable("X:\Common\Lab_Papers\Bilomics_PDAC\cmgh\Revision\Supp_tables.xlsx",'Sheet','Patients_metadata');
M=readtable("Supp_tables.xlsx",'Sheet','Patients_metadata');
M.Lymph_node_num=str2double(M.Lymph_node_num);
C=readtable('all_cancer_genes.csv');
H=readtable('all_control_genes.csv');
[Ia,Ib]=ismember(C.gene_name,t.gene_name);
indCgenes=Ib(Ia);
[Ia,Ib]=ismember(H.gene_name,t.gene_name);
indHgenes=Ib(Ia);
% compute cancer score
CS=sum(t.mat_norm(indCgenes,:))./(sum(t.mat_norm(indCgenes,:))...
    +sum(t.mat_norm(indHgenes,:)));
figure;
nexttile;
scatter(log10(M.CA_19_9),CS(indices),25,'filled');
box on;
PN=1e-6;
xx=log10(PN+M.CA_19_9);
yy=CS(indices)';
indin=find(~isnan(xx) & ~isnan(yy));
[r,p]=corr(xx(indin),yy(indin),'type','spearman');
xlabel('Log10(CA-19.9)')
title(['R=' num2str(r) ', p=' num2str(p)]);
ylabel('PDAC score')
CA199_ULN = 37; % upper limit of the norm
xline(log10(CA199_ULN),'r')
grid on; box on;axis square;
%exportgraphics(gcf, 'CA-19-9_scatter.pdf', 'ContentType', 'vector');

% additionally correlate with N
indicator=nan*zeros(length(t.sample_name),1);
indicator(indices(find(strcmpi(M.cancer,'Control')))) = 0;
indicator(indices(find(contains(M.PathologicStage,'N0'))))=1;
indicator(indices(find(contains(M.PathologicStage,'N1'))))=2;
indicator(indices(find(contains(M.PathologicStage,'N2'))))=2;
figure;
nexttile;
violinplot(CS(indices),indicator(indices));hold on;
plot([2 3],[0.97 0.97],'k');
indin=find(indicator(indices)>0);
%p=kruskalwallis(CS(indices(indin)),indicator(indices(indin)),'off');
p=ranksum(CS(indicator==1),CS(indicator==2));
set(gca,'xticklabel',{'Control','N0','N1/2'});
title('Lymph nodes status');
text(2.4,0.99,sprintf('p=%.2f',p))
ylabel('PDAC score')
grid on; box on;axis square;
exportgraphics(gcf, 'N_correlation.pdf', 'ContentType', 'vector');

fprintf("DONE!\n")