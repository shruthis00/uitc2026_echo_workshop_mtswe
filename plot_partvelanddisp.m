function [] = plot_partvelanddisp(partdisp, partvel, lat, axial, t)

for j = 1:min(length(t),30)
    subplot(1,2,1);
    imagesc(lat*1000,axial*1000,squeeze(partvel(:,:,j)));
    xlabel('Lateral (mm)');ylabel('Axial (mm)');
    title(['Particle Velocity']);
    c = colorbar();clim([-3 3]);
    c.Label.String = 'Particle Velocity (\mum/ms)';
    set(gca,'fontsize',12,'fontname','pt sans');set(gcf,'color','w');

    subplot(1,2,2);
    imagesc(lat*1000,axial*1000,squeeze(partdisp(:,:,j)));
    xlabel('Lateral (mm)');ylabel('Axial (mm)');
    title(['Particle Displacement']);
    c = colorbar();clim([-5 15]);
    c.Label.String = 'Particle Displacement (\mum)';
    set(gca,'fontsize',12,'fontname','pt sans');set(gcf,'color','w');

    sgtitle(['Particle Motion Field: Timepoint ' num2str(t(j).*1000,'%2.2f') ' ms']);
    set(gcf, 'color', 'w');
    pause(0.05);

end