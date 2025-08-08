function imagePlot = plotImageTemp(xdata,ydata,xydata,Xlabel,Ylabel,Title,Xlim,Ylim,Caxis)

imagesc(xdata,ydata,xydata);
colormap('jet'); colorbar; axis xy;
xlabel(Xlabel); ylabel(Ylabel);
title(Title);
if norm(Xlim) ~= 0
    xlim([Xlim(1,1) Xlim(1,2)]);
end
if norm(Ylim) ~= 0
    ylim([Ylim(1,1) Ylim(1,2)]);
end
if norm(Caxis) ~= 0
    caxis([Caxis(1,1) Caxis(1,2)]);
end
set(gca,'Fontsize',15); set(gca,'Fontweight','bold');

return