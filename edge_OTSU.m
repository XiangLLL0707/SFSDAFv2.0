function [T_OTSU,BW] = edge_OTSU(grayim,window)
% grayim : gray image   

    WinExt = (window-1)/2;

    [xL,yL] = size(grayim);
    
    grayim_V = reshape(grayim,xL*yL,1);

    BW1 = edge(grayim,'Canny',0.5);

    BW2 = zeros(xL,yL);
    BW2_ext = zeros(xL+2*WinExt,yL+2*WinExt);
    BW2_ext(1+WinExt:xL+WinExt,1+WinExt:yL+WinExt) = BW1;

    for i=1+WinExt:xL+WinExt
        for j=1+WinExt:yL+WinExt
            tmp = BW2_ext(i-WinExt:i+WinExt,j-WinExt:j+WinExt);
            if sum(sum(double(tmp)))>0
                BW2(i-WinExt,j-WinExt)=1;
            end
        end
    end

    BW1_v = reshape(BW1,xL*yL,1);
    edgeP_1 = grayim_V(BW1_v==1);
    [T_1,level_1]=graythresh(edgeP_1);     

    BW2_v = reshape(BW2,xL*yL,1);
    edgeP_2 = grayim_V(BW2_v==1);
    [T_2,level_2]=graythresh(edgeP_2);    %确定灰度阈值

    T_OTSU = T_2;
    BW = grayim >= T_OTSU;

    
%     figure(1)
%     subplot(2,2,1)
%     imagesc(grayim)
%     subplot(2,2,2)
%     imagesc(BW1)
%     subplot(2,2,3)
%     imagesc(BW2)
%     subplot(2,2,4)
%     imagesc(BW)
% 
% % 
%     figure(2)
%     subplot(3,1,1)
%     histogram(grayim_V,50)
%     subplot(3,1,2)
%     histogram(edgeP_1,50)
%     subplot(3,1,3)
%     histogram(edgeP_2,50)

end