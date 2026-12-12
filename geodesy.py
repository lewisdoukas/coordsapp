"""Γεωδαιτικοί υπολογισμοί μετατροπής συντεταγμένων.

Ο κώδικας προέρχεται από το dksurvey (functions/coordConversion.py) με
ελάχιστες αλλαγές: αφαιρέθηκαν οι εξαρτήσεις από tkinter/numpy και οι
βοηθητικές συναρτήσεις του elipsoides.py ενσωματώθηκαν εδώ.
"""
import math


def MoiresSeRad(gwniaMoires):
    return (gwniaMoires * math.pi) / 180


def AktinaMesimbrTomhsP(e, a, fi):
    firad = MoiresSeRad(fi)
    return a * (1 - e**2) / ((1 - e**2 * math.sin(firad)**2)**(3/2))


def AktinaKyriasKathTomhsN(e, a, fi):
    firad = MoiresSeRad(fi)
    return a / ((1 - e**2 * math.sin(firad)**2)**(1/2))



class CoordsConverter:
    def __init__(self):
        self.ED50 = {
		    'a': 6378388,
		    'lat': 1 / 297.00000564939,
		    'e': math.sqrt(2 * (1 / 297.00000564939) - (1 / 297.00000564939)**2),
		    'b': 6356911.946
	    }

        self.WGS84 = {
		    'a': 6378137,
		    'lat': 1 / 298.257223563,
		    'e': math.sqrt(2 * (1 / 298.257223563) - (1 / 298.257223563)**2),
		    'b': 6356752.314
	    }
        # Same properties as WGS84
        self.EGM = {
		    'a': 6378137,
		    'lat': 1 / 298.257223563,
		    'e':  math.sqrt(2 * (1 / 298.257223563) - (1 / 298.257223563)**2),
		    'b': 6356752.314
	    }

        self.GRS80 = {
            'a': 6378137,
            'lat': 1 / 298.257222101,
            'e':  math.sqrt(2 * (1 / 298.257222101) - (1 / 298.257222101)**2),
            'b': 6356752.314
        }

    def deg2rad(self, deg):
        return(deg * math.pi / 180)
    
    def GeodeticDistance(self, point1, point2):
        R = 6371000
        dLat = self.deg2rad(point2['lat'] - point1['lat'])
        dLong = self.deg2rad(point2['lon'] - point1['lon'])
        a = math.sin(dLat / 2) * math.sin(dLat / 2) + \
			math.cos(self.deg2rad(point1['lat'])) * math.cos(self.deg2rad(point2['lat'])) * math.sin(dLong / 2) * math.sin(dLong / 2)
        c = 2 * math.atan2(math.sqrt(a), math.sqrt(1 - a))
        d = R * c
        return(d)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#------------------- F R O M   L A T , L O N   T O   X Y Z --------------------# 
#------------------------------------------------------------------------------# 
    def lat_lon_h_TO_XYZ(self, lat, lon, h=0, ellipsoid="WGS84"):
        if ellipsoid == "WGS84":
            a = self.EGM['a']
            e = self.EGM['e']
        elif ellipsoid == "ED50":
            a = self.ED50['a']
            e = self.ED50['e']
        elif ellipsoid == "GRS80":
            a = self.GRS80['a']
            e = self.GRS80['e'] 
        else:
            raise ValueError('Άγνωστο ελλειψοειδές')
            
        n = a / (math.sqrt(1 - (e * e * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180))))
	
        X = (n + h) * math.cos(lat * math.pi / 180) * math.cos(lon * math.pi / 180) 
        Y = (n + h) * math.cos(lat * math.pi / 180) * math.sin(lon * math.pi / 180)
        Z = (n * (1 - e * e) + h) * math.sin(lat * math.pi / 180)
	
        coordinates = {'X': X, 'Y': Y, 'Z': Z}
        return(coordinates)
#******************************************************************************#   
#------------------------------------------------------------------------------# 
#------------------- F R O M   X Y Z   T O   L A T , L O N --------------------# 
#------------------------------------------------------------------------------# 
    def XYZ_TO_lat_lon_h(self, X, Y, Z, ellipsoid="WGS84"):
        if ellipsoid == "WGS84":
            a = self.EGM['a']
            e = self.EGM['e'] 
            ff = self.EGM['lat']
        elif ellipsoid == "ED50":
            a = self.ED50['a'] 
            e = self.ED50['e']
            ff = self.ED50['lat']
        elif ellipsoid == "GRS80":
            a = self.GRS80['a'] 
            e = self.GRS80['e']
            ff = self.GRS80['lat']
        else:
            raise ValueError('Άγνωστο ελλειψοειδές')
	
        lon = math.atan(Y / X)
        ge = e * e / (1 - e * e)
        gb = a * (1 - ff)
        gp = math.sqrt(X * X + Y * Y)
        gq = math.atan((Z * a) / (gp * gb))
        lat = math.atan((Z + ge * gb * math.sin(gq) * math.sin(gq) * math.sin(gq)) / (gp - e * e * a * math.cos(gq) * math.cos(gq) * math.cos(gq)))
	
        h = (gp / math.cos(lat)) - a / math.sqrt(1 - (e * e * math.sin(lat) * math.sin(lat)))
	
        coordinates = {
			'lat': lat * 180 / math.pi,
			'lon': lon * 180 / math.pi,
			'h': h
		}
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#---- F R O M   E D 5 0 - L A T , L O N   T O   W G S 8 4 - L A T , L O N -----# 
#------------------------------------------------------------------------------# 
    def lat_lon_hED50_TO_WGS84(self, lat, lon, h=0):	
        XYZ = self.lat_lon_h_TO_XYZ(lat, lon, h, "ED50")
        ED_X = XYZ['X']
        ED_Y = XYZ['Y']
        ED_Z = XYZ['Z']
	
        dx = -84.0
        dy = -95.0
        dz = -130.0
	
        W_X = ED_X + dx
        W_Y = ED_Y + dy
        W_Z = ED_Z + dz
	
        coordinates = self.XYZ_TO_lat_lon_h(W_X, W_Y, W_Z, "WGS84")
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#---- F R O M   W G S 8 4 - L A T , L O N   T O   E D 5 0 - L A T , L O N -----# 
#------------------------------------------------------------------------------# 
    def lat_lon_hWGS84_TO_ED50(self, lat, lon, h=0):
        XYZ = self.lat_lon_h_TO_XYZ(lat, lon, h, "WGS84")
        W_X = XYZ['X']
        W_Y = XYZ['Y']
        W_Z = XYZ['Z']
	    
        dx = 84.0
        dy = 95.0
        dz = 130.0
	    
        ED_X = W_X + dx
        ED_Y = W_Y + dy
        ED_Z = W_Z + dz
	
        coordinates = self.XYZ_TO_lat_lon_h(ED_X, ED_Y, ED_Z, "ED50")
        return(coordinates)
#******************************************************************************# 
#------------------------------------------------------------------------------# 
#----------------- F R O M   X Y - U T M   T O   L A T , L O N ----------------# 
#------------------------------------------------------------------------------# 
    def xyUTM_TO_lat_lon(self, x, y, zone, hemisphere, ellipsoid="WGS84"):
        if hemisphere == 1:
            y = y - 10000000
        
        FE = 500000
        FN = 0
        k0 = 0.9996
        F0 = 0 * math.pi / 180
        l1 = -180 * math.pi / 180
        W = 6 * math.pi / 180
        L0 = zone * W - (-l1 + W / 2)
	
        while L0 > 180 * 4 * math.atan(1) / 180:
            L0 = L0 - 360 * 4 * math.atan(1) / 180
		
        while L0 < -180 * 4 * math.atan(1) / 180:
            L0 = L0 + 360 * 4 * math.atan(1) / 180
	
        if ellipsoid == "WGS84":
            aa = self.WGS84['a']
            ee = self.WGS84['e'] 
        elif ellipsoid == "ED50":
            aa = self.ED50['a'] 
            ee = self.ED50['e']
        elif ellipsoid == "GRS80":
            aa = self.GRS80['a'] 
            ee = self.GRS80['e']
        else:
            raise ValueError('Άγνωστο ελλειψοειδές')

        et = math.sqrt(ee * ee / (1 - ee * ee))

        pM0 = (1 - math.pow(ee, 2) / 4 - 3 * math.pow(ee, 4) / 64 - 5 * math.pow(ee, 6) / 256) * F0
        pM0 = pM0 - (3 * math.pow(ee, 2) / 8 + 3 * math.pow(ee, 4) / 32 + 45 * math.pow(ee, 6) / 1024) * math.sin(2 * F0)
        pM0 = pM0 + (15 * math.pow(ee, 4) / 256 + 45 * math.pow(ee, 6) / 1024) * math.sin(4 * F0)
        pM0 = pM0 - (35 * math.pow(ee, 6) / 3072) * math.sin(6 * F0)
        pM0 = pM0 * aa
	
        pe1 = (1 - math.sqrt((1 - ee * ee))) / (1 + math.sqrt((1 - ee * ee)))
        pMm1 = pM0 + (y - FN) / k0
        pm1 = pMm1 / (aa * (1 - math.pow(ee, 2) / 4 - 3 * math.pow(ee, 4) / 64 - 5 * math.pow(ee, 6) / 256))
	
        f1 = (3 * pe1 / 2 - 27 * pe1 * pe1 * pe1 / 32) * math.sin(2 * pm1)	
        f1 = f1 + (21 * pe1 * pe1 / 16 - 55 * pe1 * pe1 * pe1 * pe1 / 32) * math.sin(4 * pm1)
        f1 = f1 + (151 * pe1 * pe1 * pe1 / 96) * math.sin(6 * pm1)
        f1 = f1 + (1097 * pe1 * pe1 * pe1 * pe1 / 512) * math.sin(8 * pm1)
        f1 = f1 + pm1
	
        pT1 = math.tan(f1) * math.tan(f1)
        pC1 = et * et * math.cos(f1) * math.cos(f1)
	    
        pn1 = aa / math.sqrt(1 - ee * ee * math.sin(f1) * math.sin(f1))
        pr1 = aa * (1 - ee * ee) / math.sqrt(math.pow((1 - ee * ee * math.sin(f1) * math.sin(f1)), 3))
        pD = (x - (FE)) / (pn1 * k0)
        
        lat = pD * pD / 2
        lat = lat - (5 + 3 * pT1 + 10 * pC1 - 4 * pC1 * pC1 - 9 * et * et) * pD * pD * pD * pD / 24
        lat = lat + (61 + 90 * pT1 + 298 * pC1 + 45 * pT1 * pT1 - 252 * et * et - 3 * pC1 * pC1) * pD * pD * pD * pD * pD * pD / 720
        lat = -(pn1 * math.tan(f1) / pr1) * lat
        lat = f1 + lat
	    
        lon = pD
        lon = lon - (1 + 2 * pT1 + pC1) * pD * pD * pD / 6
        lon = lon + (5 - 2 * pC1 + 28 * pT1 - 3 * pC1 * pC1 + 8 * et * et + 24 * pT1 * pT1) * pD * pD * pD * pD * pD / 120
        lon = lon / math.cos(f1)
        lon = lon + L0
	
        coordinates = {
			'lat': lat * 180 / math.pi,
			'lon': lon * 180 / math.pi
		}
        return(coordinates)
#******************************************************************************#   
#------------------------------------------------------------------------------# 
#-------------------- F R O M   L A T , L O N   T O   M G R S -----------------# 
#------------------------------------------------------------------------------#
    def lat_lon_TO_MGRS(self, lat, lon, ellipsoid="ED50"):    
        # From ED50 lat,lon to MGRS ED50 or
        # from WGS84 lat, lon to MGRS WGS84
        lt = lon + 180
        GridZoneL = math.floor(lt / 6) + 1
        ft = lat + 80
        ft = math.floor(ft / 8) + 1

        ftSwitchCase = {
            1: 'C',
            2: 'D',
            3: 'E',
            4: 'F',
            5: 'G',
            6: 'H',
            7: 'J',
            8: 'K',
            9: 'L',
            10: 'M',
            11: 'N',
            12: 'P',
            13: 'Q',
            14: 'R',
            15: 'S',
            16: 'T',
            17: 'U',
            18: 'V',
            19: 'W',
            20: 'X',
        }
        if ft != 21:
            GridZoneF = ftSwitchCase.get(ft, 'Invalid Case')
        else:
            ft = 20
            GridZoneF = 'C'

        Fo = 0
        Lo = GridZoneL * 6 - 3
        # w = 6
        Lo = Lo - 180
        k0 = 0.9996

        Fo = Fo * math.pi / 180
        Lo = Lo * math.pi / 180
        lat = lat * math.pi / 180
        lon = lon * math.pi / 180

        if ellipsoid == "ED50":
            e = self.ED50['e']
            a = self.ED50['a']
        elif ellipsoid == "WGS84":
            e = self.WGS84['e']
            a = self.WGS84['a']
        else:
            raise ValueError('Άγνωστο ελλειψοειδές')

        pT = math.tan(lat) * math.tan(lat)
        pC = (math.pow(e, 2)) * (math.pow(math.cos(lat), 2)) / (1 - math.pow(e, 2))
        pA = (lon - Lo) * math.cos(lat)
        pn = a / math.sqrt(1 - (e * e) * (math.sin(lat) * math.sin(lat)))

        pM = (1 - math.pow(e, 2) / 4 - 3 * math.pow(e, 4) / 64 - 5 * math.pow(e, 6) / 256) * lat
        pM = pM - (3 * math.pow(e, 2) / 8 + 3 * math.pow(e, 4) / 32 + 45 * math.pow(e, 6) / 1024) * math.sin(2 * lat)
        pM = pM + (15 * math.pow(e, 4) / 256 + 45 * math.pow(e, 6) / 1024) * math.sin(4 * lat)
        pM = pM - (35 * math.pow(e, 6) / 3072) * math.sin(6 * lat)
        pM = pM * a

        pM0 = (1 - math.pow(e, 2) / 4 - 3 * math.pow(e, 4) / 64 - 5 * math.pow(e, 6) / 256) * Fo
        pM0 = pM0 - (3 * math.pow(e, 2) / 8 + 3 * math.pow(e, 4) / 32 + 45 * math.pow(e, 6) / 1024) * math.sin(2 * Fo)
        pM0 = pM0 + (15 * math.pow(e, 4) / 256 + 45 * math.pow(e, 6) / 1024) * math.sin(4 * Fo)
        pM0 = pM0 - (35 * math.pow(e, 6) / 3072) * math.sin(6 * Fo)
        pM0 = pM0 * a

        et = math.sqrt(e * e / (1 - e * e))

        # Ypolohismos UTM X
        XX = 500000 + k0 * pn * (pA + (1 - pT + pC) * pA * pA * pA / 6 + (5 - 18 * pT + pT * pT + 72 * pC - 58 * et * et) * pA * pA * pA * pA * pA / 120)

        # Ypolohismos UTM Y
        YY = pA * pA / 2
        YY = YY + (5 - pT + 9 * pC + 4 * pC * pC) * pA * pA * pA * pA / 24
        YY = YY + (61 - 58 * pT + pT * pT + 600 * pC - 330 * et * et) * math.pow(pA, 6) / 720
        YY = YY * pn * math.tan(lat)
        YY = YY + pM - pM0
        YY = YY * k0
        YY = YY

        # Y offset for South Hemisphere
        if lat < 0:
            YY = YY + 10000000

        z100x = math.floor((XX) / 100000)
        z100y = math.floor((YY) / 100000)

        x100 = ((GridZoneL - (math.floor(GridZoneL / 3) * 3)) - 1) * 8 + z100x
        if x100 < 0:
            x100 = x100 + 24

        y100 = z100y - math.floor(z100y / 20) * 20 + 1

        x100SwitchCase = {
            1: 'A',
            2: 'B',
            3: 'C',
            4: 'D',
            5: 'E',
            6: 'F',
            7: 'G',
            8: 'H',
            9: 'J',
            10: 'K',
            11: 'L',
            12: 'M',
            13: 'N',
            14: 'P',
            15: 'Q',
            16: 'R',
            17: 'S',
            18: 'T',
            19: 'U',
            20: 'V',
            21: 'W',
            22: 'X',
            23: 'Y',
            24: 'Z'
        }
        LX100 = x100SwitchCase.get(x100, 'Invalid Case')

        if (GridZoneL - math.floor(GridZoneL / 2) * 2) == 0:
            y100 = y100 + 5  # Se Artia Zoni, metathesi tou deyteroy xaraktira, Oi xaraktires gia Y epanalambanontai. Ara meta ton 20 epistrefo
        if y100 > 20:
            y100 = y100 - 20										

        y100SwitchCase = {
            1: 'A',
            2: 'B',
            3: 'C',
            4: 'D',
            5: 'E',
            6: 'F',
            7: 'G',
            8: 'H',
            9: 'J',
            10: 'K',
            11: 'L',
            12: 'M',
            13: 'N',
            14: 'P',
            15: 'Q',
            16: 'R',
            17: 'S',
            18: 'T',
            19: 'U',
            20: 'V'
        }
        LY100 = y100SwitchCase.get(y100, 'Invalid Case')
       
        xxxx = XX - math.floor((XX) / 100000) * 100000
        yyyy = YY - math.floor((YY) / 100000) * 100000
        xxxx = round(xxxx)
        yyyy = round(yyyy)
        
        lenxxxx = len(str(xxxx))
        lenyyyy = len(str(yyyy))

        out = [GridZoneL, GridZoneF, LX100, LY100]

        if lenxxxx == 5:
            out4 = str(xxxx)
        elif lenxxxx == 4:
            out4 = '0' + str(xxxx)
        elif lenxxxx == 3:
            out4 = '00' + str(xxxx)
        elif lenxxxx == 2:
            out4 = '000' + str(xxxx)
        elif lenxxxx == 1:
            out4 = '0000' + str(xxxx)
        else:
            out4 = str(xxxx)
        out.append(out4)

        if lenyyyy == 5:
            out5 = str(yyyy)
        elif lenyyyy == 4:
            out5 = '0' + str(yyyy)
        elif lenyyyy == 3:
            out5 = '00' + str(yyyy)
        elif lenyyyy == 2:
            out5 = '000' + str(yyyy)
        elif lenyyyy == 1:
            out5 = '0000' + str(yyyy)
        else:
            out5 = str(yyyy)
        out.append(out5)

        mgrsZone = ''.join(map(str, out[:2]))
        mgrs1000x1000 = ''.join(map(str, out[2:4]))
        mgrsX = out[4]
        mgrsY = out[5]
        mgrsCoords = f'{mgrsZone} {mgrs1000x1000} {mgrsX} {mgrsY}'
        return(mgrsCoords)
#******************************************************************************#  
#------------------------------------------------------------------------------# 
#-------------------- F R O M   M G R S   T O   X Y - U T M -------------------# 
#------------------------------------------------------------------------------#
    def MGRS_TO_UTM(self, GZD, square100km, x, y):
        z1 = int(GZD[:2])
        z2 = GZD[2:]
        t1 = square100km[0]
        t2 = square100km[1]

        z2SwitchCase = {
            'C': 1,
            'D': 2,
            'E': 3,
            'F': 4,
            'G': 5,
            'H': 6,
            'J': 7,
            'K': 8,
            'L': 9,
            'M': 10,
            'N': 11,
            'P': 12,
            'Q': 13,
            'R': 14,
            'S': 15,
            'T': 16,
            'U': 17,
            'V': 18,
            'W': 19,
            'X': 20
        }
        ft = z2SwitchCase.get(z2, 'Invalid Case')
        ft = ft - 11
        if ft > 0:
            y100km = ft * 10**6
            hemisphere = 'N'
        else:
            y100km = 10**7 + ft * 10**6
            hemisphere = 'S'

        t1SwitchCase = {
            'A': 1,
            'B': 2,
            'C': 3,
            'D': 4,
            'E': 5,
            'F': 6,
            'G': 7,
            'H': 8,
            'J': 1,
            'K': 2,
            'L': 3,
            'M': 4,
            'N': 5,
            'P': 6,
            'Q': 7,
            'R': 8,
            'S': 1,
            'T': 2,
            'U': 3,
            'V': 4,
            'W': 5,
            'X': 6,
            'Y': 7,
            'Z': 8
        }
        x100 = t1SwitchCase.get(t1, 'Invalid Case')
             
        t2SwitchCase = {
            'A': 1,
            'B': 2,
            'C': 3,
            'D': 4,
            'E': 5,
            'F': 6,
            'G': 7,
            'H': 8,
            'J': 9,
            'K': 10,
            'L': 11,
            'M': 12,
            'N': 13,
            'P': 14,
            'Q': 15,
            'R': 16,
            'S': 17,
            'T': 18,
            'U': 19,
            'V': 20
        }
        y100 = t2SwitchCase.get(t2, 'Invalid Case')
        z100x = x100 * 100000

        y100 = y100 - 1
        if (z1 - math.floor(z1 / 2) * 2) == 0:
            y100 = y100 - 5

        if y100 < 0:
            y100 = y100 + 20

        tempx = z100x + x
        # Διόρθωση σε σχέση με το dksurvey: ο αρχικός βρόχος σύγκρινε τη συμβολοσειρά MGRS
        # με ακέραιο και δεν έβρισκε ποτέ τη σωστή σειρά 100 km, με αποτέλεσμα σφάλματα
        # εκατοντάδων km. Εδώ δοκιμάζουμε τις σειρές ανά 2.000 km και κρατάμε αυτή που
        # ταιριάζει με τη ζώνη πλάτους (γράμμα) του GZD.
        bands = 'CDEFGHJKLMNPQRSTUVWX'
        found = None
        for k in range(0, 5):
            tempy = (y100 + k * 20) * 100000 + y
            ll = self.xyUTM_TO_lat_lon(tempx, tempy, z1, 0)
            idx = int((ll['lat'] + 80) // 8)
            band = bands[min(max(idx, 0), len(bands) - 1)]
            if band == z2:
                found = tempy
                break
        if found is None:
            raise ValueError('Το MGRS δεν αντιστοιχεί σε έγκυρη θέση (έλεγχος ζώνης/γράμματος).')
        xUTM = tempx
        yUTM = found
        coordinates = {
            'zone': f'{GZD[:2]}{hemisphere}',
            'x': xUTM,
            'y': yUTM
        }
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#------ F R O M   W G S 8 4 - L A T , L O N   T O   E G S A 8 7 - X , Y -------# 
#------------------------------------------------------------------------------#
    def lat_lonWGS84_TO_EGSA87(self, lat, lon, h=0):
        par = math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180)))
        n = self.EGM['a'] / (math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180))))

        W_x = (n + h) * math.cos(lat * math.pi / 180) * math.cos(lon * math.pi / 180)
        W_y = (n + h) * math.cos(lat * math.pi / 180) * math.sin(lon * math.pi / 180)
        W_z = (n * (1 - self.EGM['e'] * self.EGM['e']) + h) * math.sin(lat * math.pi / 180)

        dx = 199.723
        dy = -74.03
        dz = -246.018

        E_x = W_x + dx
        E_y = W_y + dy
        E_z = W_z + dz

        E_mik = math.atan(E_y / E_x) * 180 / math.pi

        F0 = math.atan(E_z / ((1 - self.EGM['e'] * self.EGM['e']) * math.sqrt(E_x * E_x + E_y * E_y)))
        f1 = math.atan((E_z + self.EGM['e'] * self.EGM['e'] * (self.EGM['a'] / par) * math.sin(F0)) / (math.sqrt(E_x * E_x + E_y * E_y)))

        while abs(F0 - f1) > 0.000000001 * math.pi / 180:
            F0 = f1
            f1 = math.atan((E_z + self.EGM['e'] * self.EGM['e'] * (self.EGM['a'] / par) * math.sin(F0)) / (math.sqrt(E_x * E_x + E_y * E_y)))

        E_plat = f1 * 180 / math.pi

        lon = E_mik * math.pi / 180
        lat = E_plat * math.pi / 180

        gp = math.sqrt(E_x**2 + E_y**2)
        E_height = (gp / math.cos(lat)) - self.GRS80['a'] / math.sqrt(1 - (self.GRS80['e']**2 * math.sin(lat) * math.sin(lat)))
        n = self.EGM['a'] / (math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat) * math.sin(lat))))

        M0 = 1 + 3 * self.EGM['e'] * self.EGM['e'] / 4 + 45 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 64 + 175 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 256 + 11025 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 16384
        m2 = 3 * self.EGM['e'] * self.EGM['e'] / 8 + 15 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 32 + 525 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 1024 + 2205 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 4096
        M4 = 15 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 256 + 105 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 1024 + 2205 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 8820
        M6 = 35 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 3072 + 315 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 12288
        M8 = 315 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 130784

        m = self.EGM['a'] * (1 - self.EGM['e'] * self.EGM['e']) * (M0 * lat - m2 * math.sin(2 * lat) + M4 * math.sin(4 * lat) - M6 * math.sin(6 * lat) + M8 * math.sin(8 * lat))

        k0 = 0.9996
        L0 = 24 * math.pi / 180

        et = (math.sqrt((self.EGM['a'] * self.EGM['a'] - self.EGM['b'] * self.EGM['b']) / (self.EGM['b'] * self.EGM['b'])))

        y = k0 * m + k0 * n * math.cos(lat) * math.sin(lat) * (lon - L0) * (lon - L0) / 2
        y = y + k0 * n * math.sin(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (5 - math.tan(lat) * math.tan(lat) + 9 * et * et * math.cos(lat) * math.cos(lat) + 4 * (et * et * math.cos(lat) * math.cos(lat))**2) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 24
        y = y + k0 * n * math.sin(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (61 - 58 * math.tan(lat) * math.tan(lat) + math.tan(lat) * math.tan(lat) * math.tan(lat) * math.tan(lat)) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 720

        x = 500000 + k0 * n * math.cos(lat) * (lon - L0)
        x = x + k0 * n * math.cos(lat) * math.cos(lat) * math.cos(lat) * (1 - math.tan(lat) * math.tan(lat) + et * et * math.cos(lat) * math.cos(lat)) * (lon - L0) * (lon - L0) * (lon - L0) / 6
        x = x + k0 * n * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (5 - 18 * math.tan(lat) * math.tan(lat) + math.tan(lat) * math.tan(lat) * math.tan(lat) * math.tan(lat) + 14 * et * et * math.cos(lat) * math.cos(lat) - 58 * et * et * math.sin(lat) * math.sin(lat)) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 120

        coordinates = {
            'xEGSA': x,
            'yEGSA': y,
            'X': E_x,
            'Y': E_y,
            'Z': E_z,
            'lat': E_plat,
            'lon': E_mik,
            'h': E_height
        }
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#------ F R O M   E G S A 8 7 - X , Y   T O   W G S 8 4 - L A T , L O N -------# 
#------------------------------------------------------------------------------#
    def EGSA87_TO_lat_lonWGS84(self, x, y, h=0):
        k0 = 0.9996
        DX = x - 500000
        L0 = 24
        F0 = 10
        dy = 10
        df = 10

        while abs(dy) > 0.0000005:
            e = self.EGM['e']
            a = self.EGM['a']

            M0 = 1 + 3 * math.pow(e, 2) / 4 + 45 * math.pow(e, 4) / 64 + 175 * math.pow(e, 6) / 256 + 11025 * math.pow(e, 8) / 16384
            m2 = 3 * math.pow(e, 2) / 8 + 15 * math.pow(e, 4) / 32 + 525 * math.pow(e, 6) / 1024 + 2205 * math.pow(e, 8) / 4096
            M4 = 15 * math.pow(e, 4) / 256 + 105 * math.pow(e, 6) / 1024 + 2205 * math.pow(e, 8) / 8820
            M6 = 35 * math.pow(e, 6) / 3072 + 315 * math.pow(e, 8) / 12288
            M8 = 315 * math.pow(e, 8) / 130784

            m = a * (1 - math.pow(e, 2)) * (M0 * F0 * math.pi / 180 - m2 * math.sin(2 * F0 * math.pi / 180) + M4 * math.sin(4 * F0 * math.pi / 180) - M6 * math.sin(6 * F0 * math.pi / 180) + M8 * math.sin(8 * F0 * math.pi / 180))

            if y / k0 - m > 0:
                F0 = F0 + df
            
            if y / k0 - m < 0:
                df = df / 2 
                F0 = F0 - df

            dy = y / k0 - m

        F0 = F0

        ee = self.EGM['e']
        et = math.sqrt(ee * ee / (1 - ee * ee))
        aa = self.EGM['a']
        bb = self.EGM['b']

        N0 = aa / math.sqrt(1 - ee * ee * math.sin(F0 * math.pi / 180) * math.sin(F0 * math.pi / 180))
        p0 = aa * (1 - ee * ee) / math.sqrt(math.pow((1 - ee * ee * math.sin(F0 * math.pi / 180) * math.sin(F0 * math.pi / 180)), 3))
        t0 = math.tan(F0 * math.pi / 180)
        nn0 = math.sqrt(et * et * math.cos(F0 * math.pi / 180) * math.cos(F0 * math.pi / 180))

        lat = F0 - ((t0 / (2 * k0 * k0 * N0 * p0))) * DX * DX * 180 / math.pi
        lat = lat + ((t0 / (24 * k0 * k0 * k0 * k0 * p0 * N0 * N0 * N0)) * (5 + 3 * t0 * t0 + nn0 * nn0 - 4 * nn0 * nn0 * nn0 * nn0 - 9 * t0 * t0 * nn0 * nn0)) * DX * DX * DX * DX * 180 / math.pi
        lat = lat - ((t0 / (720 * math.pow(k0, 6) * p0 * math.pow(N0, 5))) * (61 + 90 * math.pow(t0, 2) + 45 * math.pow(t0, 4))) * math.pow(DX, 6) * 180 / math.pi

        lon = L0 + (1 / (k0 * N0 * math.cos(F0 * math.pi / 180))) * DX * 180 / math.pi
        lon = lon - (1 / (6 * math.pow(k0, 3) * math.pow(N0, 3) * math.cos(F0 * math.pi / 180))) * (1 + 2 * math.pow(t0, 2) + math.pow(nn0, 2)) * math.pow(DX, 3) * 180 / math.pi
        lon = lon + (1 / (120 * math.pow(k0, 5) * math.pow(N0, 5) * math.cos(F0 * math.pi / 180))) * (5 + 6 * math.pow(nn0, 2) + 28 * math.pow(t0, 2) + 8 * math.pow(t0, 2) * math.pow(nn0, 2) + 24 * math.pow(t0, 4) - 3 * math.pow(nn0, 4) - 4 * math.pow(nn0, 6) + 4 * math.pow(t0, 2) * math.pow(nn0, 4) + 24 * math.pow(t0, 2) * math.pow(nn0, 6)) * math.pow(DX, 5) * 180 / math.pi
        # lon = lon - (1 / (5040 *  math.pow(k0 ,7) * math.pow(N0, 7) * math.cos(F0 * math.pi / 180))) * (61 + 66 *  math.pow(t0 ,2) + 1320 *  math.pow(t0 , 4) + 720 *  math.pow(t0 , 6)) *  math.pow(DX, 7) * 180 / math.pi

        par = math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180)))
        n = self.EGM['a'] / (math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180))))

        E_x = (n + h) * math.cos(lat * math.pi / 180) * math.cos(lon * math.pi / 180)
        E_y = (n + h) * math.cos(lat * math.pi / 180) * math.sin(lon * math.pi / 180)
        E_z = (n * (1 - self.EGM['e'] * self.EGM['e']) + h) * math.sin(lat * math.pi / 180)

        dx = 199.723
        _dy = -74.03
        dz = -246.018

        W_x = E_x - dx
        W_y = E_y - _dy
        W_z = E_z - dz

        E_mik = math.atan(W_y / W_x) * 180 / math.pi

        _F0 = math.atan(E_z / ((1 - self.EGM['e'] * self.EGM['e']) * math.sqrt(W_x * W_x + W_y * W_y)))

        f1 = math.atan((W_z + self.EGM['e'] * self.EGM['e'] * (self.EGM['a'] / par) * math.sin(_F0)) / (math.sqrt(W_x * W_x + W_y * W_y)))

        while abs(_F0 - f1) > 0.000000001 * math.pi / 180:
            _F0 = f1
            f1 = math.atan((W_z + self.EGM['e'] * self.EGM['e'] * (self.EGM['a'] / par) * math.sin(_F0)) / (math.sqrt(W_x * W_x + W_y * W_y)))

        E_plat = f1 * 180 / math.pi

        lon = E_mik
        lat = E_plat

        latR = lat * math.pi / 180
        gp = math.sqrt(W_x**2 + W_y**2)
        W_height = (gp / math.cos(latR)) - self.GRS80['a'] / math.sqrt(1 - (self.GRS80['e']**2 * math.sin(latR) * math.sin(latR)))

        coordinates = {
            'lat': lat,
            'lon': lon,
            'h': W_height
        }
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#-------------- F R O M   E G S A 8 7 - L A T , L O N   T O   X , Y -----------# 
#------------------------------------------------------------------------------#
    def EGSA87lat_lon_TO_xy(self, E_plat, E_mik):
        lat = E_plat * math.pi / 180
        lon = E_mik * math.pi / 180
        
        n = self.EGM['a'] / (math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat) * math.sin(lat))))

        M0 = 1 + 3 * self.EGM['e'] * self.EGM['e'] / 4 + 45 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 64 + 175 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 256 + 11025 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 16384
        m2 = 3 * self.EGM['e'] * self.EGM['e'] / 8 + 15 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 32 + 525 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 1024 + 2205 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 4096
        M4 = 15 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 256 + 105 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 1024 + 2205 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 8820
        M6 = 35 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 3072 + 315 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 12288
        M8 = 315 * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] * self.EGM['e'] / 130784

        m = self.EGM['a'] * (1 - self.EGM['e'] * self.EGM['e']) * (M0 * lat - m2 * math.sin(2 * lat) + M4 * math.sin(4 * lat) - M6 * math.sin(6 * lat) + M8 * math.sin(8 * lat))

        k0 = 0.9996
        L0 = 24 * math.pi / 180

        et = (math.sqrt((self.EGM['a'] * self.EGM['a'] - self.EGM['b'] * self.EGM['b']) / (self.EGM['b'] * self.EGM['b'])))

        y = k0 * m + k0 * n * math.cos(lat) * math.sin(lat) * (lon - L0) * (lon - L0) / 2
        y = y + k0 * n * math.sin(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (5 - math.tan(lat) * math.tan(lat) + 9 * et * et * math.cos(lat) * math.cos(lat) + 4 * (et * et * math.cos(lat) * math.cos(lat))**2) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 24
        y = y + k0 * n * math.sin(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (61 - 58 * math.tan(lat) * math.tan(lat) + math.tan(lat) * math.tan(lat) * math.tan(lat) * math.tan(lat)) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 720

        x = 500000 + k0 * n * math.cos(lat) * (lon - L0)
        x = x + k0 * n * math.cos(lat) * math.cos(lat) * math.cos(lat) * (1 - math.tan(lat) * math.tan(lat) + et * et * math.cos(lat) * math.cos(lat)) * (lon - L0) * (lon - L0) * (lon - L0) / 6
        x = x + k0 * n * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * math.cos(lat) * (5 - 18 * math.tan(lat) * math.tan(lat) + math.tan(lat) * math.tan(lat) * math.tan(lat) * math.tan(lat) + 14 * et * et * math.cos(lat) * math.cos(lat) - 58 * et * et * math.sin(lat) * math.sin(lat)) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) * (lon - L0) / 120

        coordinates = {
            'x': x,
            'y': y,
        }
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#-------- F R O M   E G S A 8 7 - X , Y   T O   L A T , L O N , X Y Z ---------# 
#------------------------------------------------------------------------------#
    def EGSA87xy_TO_lat_lon_AND_XYZ(self, x, y, h=0):
        k0 = 0.9996
        DX = x - 500000
        L0 = 24
        F0 = 10
        dy = 10
        df = 10

        while abs(dy) > 0.0000005:
            e = self.EGM['e']
            a = self.EGM['a']

            M0 = 1 + 3 * math.pow(e, 2) / 4 + 45 * math.pow(e, 4) / 64 + 175 * math.pow(e, 6) / 256 + 11025 * math.pow(e, 8) / 16384
            m2 = 3 * math.pow(e, 2) / 8 + 15 * math.pow(e, 4) / 32 + 525 * math.pow(e, 6) / 1024 + 2205 * math.pow(e, 8) / 4096
            M4 = 15 * math.pow(e, 4) / 256 + 105 * math.pow(e, 6) / 1024 + 2205 * math.pow(e, 8) / 8820
            M6 = 35 * math.pow(e, 6) / 3072 + 315 * math.pow(e, 8) / 12288
            M8 = 315 * math.pow(e, 8) / 130784

            m = a * (1 - math.pow(e, 2)) * (M0 * F0 * math.pi / 180 - m2 * math.sin(2 * F0 * math.pi / 180) + M4 * math.sin(4 * F0 * math.pi / 180) - M6 * math.sin(6 * F0 * math.pi / 180) + M8 * math.sin(8 * F0 * math.pi / 180))

            if y / k0 - m > 0:
                F0 = F0 + df
            
            if y / k0 - m < 0:
                df = df / 2 
                F0 = F0 - df

            dy = y / k0 - m

        F0 = F0

        ee = self.EGM['e']
        et = math.sqrt(ee * ee / (1 - ee * ee))
        aa = self.EGM['a']
        bb = self.EGM['b']

        N0 = aa / math.sqrt(1 - ee * ee * math.sin(F0 * math.pi / 180) * math.sin(F0 * math.pi / 180))
        p0 = aa * (1 - ee * ee) / math.sqrt(math.pow((1 - ee * ee * math.sin(F0 * math.pi / 180) * math.sin(F0 * math.pi / 180)), 3))
        t0 = math.tan(F0 * math.pi / 180)
        nn0 = math.sqrt(et * et * math.cos(F0 * math.pi / 180) * math.cos(F0 * math.pi / 180))

        lat = F0 - ((t0 / (2 * k0 * k0 * N0 * p0))) * DX * DX * 180 / math.pi
        lat = lat + ((t0 / (24 * k0 * k0 * k0 * k0 * p0 * N0 * N0 * N0)) * (5 + 3 * t0 * t0 + nn0 * nn0 - 4 * nn0 * nn0 * nn0 * nn0 - 9 * t0 * t0 * nn0 * nn0)) * DX * DX * DX * DX * 180 / math.pi
        lat = lat - ((t0 / (720 * math.pow(k0, 6) * p0 * math.pow(N0, 5))) * (61 + 90 * math.pow(t0, 2) + 45 * math.pow(t0, 4))) * math.pow(DX, 6) * 180 / math.pi

        lon = L0 + (1 / (k0 * N0 * math.cos(F0 * math.pi / 180))) * DX * 180 / math.pi
        lon = lon - (1 / (6 * math.pow(k0, 3) * math.pow(N0, 3) * math.cos(F0 * math.pi / 180))) * (1 + 2 * math.pow(t0, 2) + math.pow(nn0, 2)) * math.pow(DX, 3) * 180 / math.pi
        lon = lon + (1 / (120 * math.pow(k0, 5) * math.pow(N0, 5) * math.cos(F0 * math.pi / 180))) * (5 + 6 * math.pow(nn0, 2) + 28 * math.pow(t0, 2) + 8 * math.pow(t0, 2) * math.pow(nn0, 2) + 24 * math.pow(t0, 4) - 3 * math.pow(nn0, 4) - 4 * math.pow(nn0, 6) + 4 * math.pow(t0, 2) * math.pow(nn0, 4) + 24 * math.pow(t0, 2) * math.pow(nn0, 6)) * math.pow(DX, 5) * 180 / math.pi
        # lon = lon - (1 / (5040 *  math.pow(k0 ,7) * math.pow(N0, 7) * math.cos(F0 * math.pi / 180))) * (61 + 66 *  math.pow(t0 ,2) + 1320 *  math.pow(t0 , 4) + 720 *  math.pow(t0 , 6)) *  math.pow(DX, 7) * 180 / math.pi

        par = math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180)))
        n = self.EGM['a'] / (math.sqrt(1 - (self.EGM['e'] * self.EGM['e'] * math.sin(lat * math.pi / 180) * math.sin(lat * math.pi / 180))))

        E_x = (n + h) * math.cos(lat * math.pi / 180) * math.cos(lon * math.pi / 180)
        E_y = (n + h) * math.cos(lat * math.pi / 180) * math.sin(lon * math.pi / 180)
        E_z = (n * (1 - self.EGM['e'] * self.EGM['e']) + h) * math.sin(lat * math.pi / 180)

        gp = math.sqrt(E_x**2 + E_y**2)
        latR = lat * math.pi / 180
        E_height = (gp / math.cos(latR)) - self.GRS80['a'] / math.sqrt(1 - (self.GRS80['e']**2 * math.sin(latR) * math.sin(latR)))

        coordinates = {
            'X': E_x,
            'Y': E_y,
            'Z': E_z,
            'lat': lat,
            'lon': lon,
            'h': E_height
        }
        return(coordinates)
#******************************************************************************#
#------------------------------------------------------------------------------# 
#-------- F R O M   E G S A 8 7 - X , Y   T O   L A T , L O N , X Y Z ---------# 
#------------------------------------------------------------------------------#
    def lat_lon_TO_UTM(self, lat, lon, crs):
        if math.floor(lon) >= 18 and math.floor(lon) <= 24:
            meanL = 21
            zone = 34
        elif math.floor(lon) >= 24 and math.floor(lon) <= 30:
            meanL = 27
            zone = 35
        else:
            meanL = 0
            zone = 0
        
        if meanL > 0:
            fi = MoiresSeRad(lat)
            dl = MoiresSeRad(lon - meanL)

            if crs == "WGS84":
                e = self.EGM['e']
                a = self.EGM['a']
                b = self.EGM['b']
            else:
                e = self.ED50['e']
                a = self.ED50['a']
                b = self.ED50['b']

            p = AktinaMesimbrTomhsP(e, a, lat)
            t = math.tan(fi)
            N1 = AktinaKyriasKathTomhsN(e, a, lat)
            y0 = N1 / p

            y1 = (dl**2/2) * N1 * math.sin(fi) * math.cos(fi)
            y2 = (dl**4/24) * N1 * math.sin(fi) * math.cos(fi)**3 * (4 * y0**2 + y0 - t**2)
            y3 = (dl**6/720) * N1 * math.sin(fi) * math.cos(fi)**5 * (8 * y0 * (11 -24 * t**2) \
                 -28 * y0**3 * (1 - 6 * t**2) + y0**2 * (1 - 32 * t**2) - y0** 2 * t**2 + t**4)
            y4 = (dl**8/40320) * N1 * math.sin(fi) * math.cos(fi)**7 * (11835 - 3111 * t**2 + 543 * t**4 - t**6)

            M0 = 1 - e**2 / 4 - 3 * e**4 / 64 - 5 * e**6 / 256
            M2 = (3/8) * (e**2 + e**4 / 4 + 15 * e**6 / 128)
            M4 = (15/256) * (e**4 + 3 * e**6 / 4)
            M6 = (35/3072) * e**6
            M = a * (M0 * fi - M2 * math.sin(2 * fi) + M4 * math.sin(4 * fi) - M6 * math.sin(6 * fi))
            x1 = (dl**2/6) * math.cos(fi)**2 * (y0 - t**2)
            x2 = (dl**4/120) * math.cos(fi)**4 * (4 * y0 **3 * (1 - 6 * t**2) + y0**2 * (1 + 8 * t**4) - y0**2 * t**2 + t**4)
            x3 = (dl**6/5040) * math.cos(fi)**6 * (61 - 479 * t**2 + 179 * t**4 - t**6)

            x = 500000 + 0.9996 * N1 * dl * math.cos(fi) * (1 + x1 + x2 + x3)
            y = 0.9996 * (M + y1 + y2 + y3 + y4) 

            if zone > 0:
                zone = f"{zone}N" if lat >= 0 else f"{zone}S"
            
            coords = {"zone": zone, "x": round(x, 3), "y": round(y, 3)}
            return(coords)
        
        else:
            raise ValueError('Η μετατροπή σε UTM υποστηρίζεται μόνο για τις ζώνες 34 και 35 (Ελλάδα).')
