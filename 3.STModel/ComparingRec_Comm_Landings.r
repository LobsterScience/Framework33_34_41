

rec34 = readRDS(file.path('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/SurveyIndices/RecruitN/LFA34_RecruitN_data.rds'))$main
comm34 = read.csv(file.path('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/SurveyIndices/CommercialB/LFA34CommercialBiomassIndex.csv'))

l34 = subset(lobster.db('seasonal.landings'),select=c(SYEAR,LFA34))

l34$LYEAR = as.numeric(substring(l34$SYEAR,6,9))

c34 = subset(comm34,select=c(LYEAR,est))
names(c34)[2]='Com'
r34 = subset(rec34,select=c(LYEAR,est))
names(r34)[2]='rec'

co = merge(l34,c34)
co$Com_s = scale(co$Com)
co$LFA34_s = scale(co$LFA34)
cor.test(co$Com,co$LFA34)
ggplot(co,aes(x=LYEAR))+
  geom_line(aes(y=Com_s,colour='CBI'),lwd=1.5)+
  geom_line(aes(y=LFA34_s,colour='Landings'),lwd=1.5)+
  labs(x='Year',y='Standardized Index')+
  scale_colour_manual(name = NULL,values = c("CBI" = "red", "Landings" = "blue"))+
theme_test(base_size = 14)

save_ggplot(filename = file.path('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/SurveyIndices/CBI_2_Landings34.png'))
#rec entering the fishery
r34$LYEAR = r34$LYEAR+1
co = merge(r34,l34)

co$rec_s = scale(co$rec)
co$LFA34_s = scale(co$LFA34)



ggplot(co,aes(x=LYEAR))+
  geom_line(aes(y=rec_s,colour='RAI'),lwd=1.5)+
  geom_line(aes(y=LFA34_s,colour='Landings'),lwd=1.5)+
  labs(x='Year',y='Standardized Index')+
  scale_colour_manual(name = NULL,values = c("RAI" = "red", "Landings" = "blue"))+
  theme_test(base_size = 14)
save_ggplot(filename = file.path('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/SurveyIndices/RAI_2_Landings34.png'))


cor.test((co$rec),(co$LFA34))
